#include "Parameters.h"
#include "FileUtil.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"

#include <climits>
int createsubdb(int argc, const char **argv, const Command& command) {
    Parameters& par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, 0, 0);

    FILE *orderFile = NULL;
    const bool orderUsesDbIndex = FileUtil::fileExists(par.db1Index.c_str());
    if (orderUsesDbIndex) {
        orderFile = fopen(par.db1Index.c_str(), "r");
    } else {
        if(FileUtil::fileExists(par.db1.c_str())){
            orderFile = fopen(par.db1.c_str(), "r");
        }else{
            Debug(Debug::ERROR) << "File " << par.db1 << " does not exist.\n";
            EXIT(EXIT_FAILURE);
        }
    }

    const bool lookupMode = par.dbIdMode == Parameters::ID_MODE_LOOKUP;
    int dbMode = DBReader<size_t>::USE_INDEX|DBReader<size_t>::USE_DATA;
    if (lookupMode) {
        dbMode |= DBReader<size_t>::USE_LOOKUP_REV;
    }
    DBReader<size_t> reader(par.db2.c_str(), par.db2Index.c_str(), 1, dbMode);
    reader.open(DBReader<size_t>::NOSORT);
    const bool isCompressed = reader.isCompressed();

    const bool preserveMissingResultEntries =
            (Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_PREFILTER_RES)
             || Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_PREFILTER_REV_RES)
             || Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_ALIGNMENT_RES)
             || Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_CLUSTER_RES));
    const bool useSoftMode = (par.subDbMode == Parameters::SUBDB_MODE_SOFT) && (preserveMissingResultEntries == false);

    DBWriter writer(par.db3.c_str(), par.db3Index.c_str(), 1, 0, Parameters::DBTYPE_OMIT_FILE);
    writer.open();
    // getline reallocs automatic
    char *line = NULL;
    size_t len = 0;
    char dbKey[256];
    size_t prevKey = 0;
    bool isOrdered = true;
    while (getline(&line, &len, orderFile) != -1) {
        Util::parseKey(line, dbKey);
        size_t key;
        size_t outputKey;
        size_t id = SIZE_MAX;
        if (lookupMode) {
            size_t lookupId = reader.getLookupIdByAccession(dbKey);
            if (lookupId == SIZE_MAX) {
                Debug(Debug::WARNING) << "Could not find name " << dbKey << " in lookup\n";
                continue;
            }
            key = reader.getLookupKey(lookupId);
            outputKey = key;
            id = reader.getId(key);
        } else {
            key = Util::fast_atoi<size_t>(dbKey);
            if (useSoftMode && orderUsesDbIndex == false && key < reader.getSize()) {
                id = key;
                outputKey = reader.getDbKey(id);
            } else {
                outputKey = key;
                id = reader.getId(key);
            }
        }

        isOrdered &= (prevKey <= outputKey);
        prevKey = outputKey;
        if (id == SIZE_MAX) {
            if (preserveMissingResultEntries) {
                writer.writeData("", 0, outputKey, 0, true, false);
                writer.writeIndexEntry(outputKey, writer.getStart(0), 1, 0);
                continue;
            } else {
                Debug(Debug::WARNING) << "Key " << dbKey << " not found in database\n";
                continue;
            }
        }
        if (useSoftMode) {
            writer.writeIndexEntry(outputKey, reader.getOffset(id), reader.getEntryLen(id), 0);
        } else {
            char* data = reader.getDataUncompressed(id);
            size_t originalLength = reader.getEntryLen(id);
            size_t entryLength = std::max(originalLength, static_cast<size_t>(1)) - 1;

            if (isCompressed) {
                // copy also the null byte since it contains the information if compressed or not
                entryLength = *(reinterpret_cast<unsigned int *>(data)) + sizeof(unsigned int) + 1;
                writer.writeData(data, entryLength, outputKey, 0, false, false);
            } else {
                writer.writeData(data, entryLength, outputKey, 0, true, false);
            }
            // do not write null byte since
            writer.writeIndexEntry(outputKey, writer.getStart(0), originalLength, 0);
        }
    }
    // merge any kind of sequence database
    const bool shouldMerge = Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_HMM_PROFILE)
                             || Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_AMINO_ACIDS)
                             || Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES);
    writer.close(shouldMerge, !isOrdered);
    if (useSoftMode) {
        DBReader<size_t>::softlinkDb(par.db2, par.db3, DBFiles::DATA);
    }
    DBWriter::writeDbtypeFile(par.db3.c_str(), reader.getDbtype(), isCompressed);
    DBReader<size_t>::softlinkDb(par.db2, par.db3, DBFiles::SEQUENCE_ANCILLARY);

    free(line);
    reader.close();
    if (fclose(orderFile) != 0) {
        Debug(Debug::ERROR) << "Cannot close file " << par.db1 << "\n";
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
