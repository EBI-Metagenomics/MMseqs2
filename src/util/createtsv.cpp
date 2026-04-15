#include "Parameters.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "IndexReader.h"
#include "FileUtil.h"

#ifdef OPENMP
#include <omp.h>

#endif

#ifndef SIZE_T_MAX
#define SIZE_T_MAX ((size_t) -1)
#endif

static std::string resolveIndexReaderSuffix(const std::string &dataName, int databaseType) {
    if (databaseType & IndexReader::HEADERS) {
        return "_h";
    }
    if (databaseType & IndexReader::SRC_HEADERS) {
        if (FileUtil::fileExists((dataName + "_seq_h.dbtype").c_str())) {
            return "_seq_h";
        }
        return "_h";
    }
    if (databaseType & IndexReader::SRC_SEQUENCES) {
        if (FileUtil::fileExists((dataName + "_seq.dbtype").c_str())) {
            return "_seq";
        }
        return "";
    }
    return "";
}

int createtsv(int argc, const char **argv, const Command &command) {
    Parameters &par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, Parameters::PARSE_VARIADIC, 0);

    bool queryNucs = Parameters::isEqualDbtype(FileUtil::parseDbType(par.db1.c_str()), Parameters::DBTYPE_NUCLEOTIDES);
    bool targetNucs = Parameters::isEqualDbtype(FileUtil::parseDbType(par.db2.c_str()), Parameters::DBTYPE_NUCLEOTIDES);
    int queryHeaderType = (queryNucs) ? IndexReader::SRC_HEADERS : IndexReader::HEADERS;
    queryHeaderType = (par.idxSeqSrc == 0) ? queryHeaderType :  (par.idxSeqSrc == 1) ?  IndexReader::HEADERS : IndexReader::SRC_HEADERS;
    const std::string queryHeaderData = par.db1 + resolveIndexReaderSuffix(par.db1, queryHeaderType);
    const std::string queryHeaderIndex = queryHeaderData + ".index";
    DBReader<size_t> queryHeaderDb(queryHeaderData.c_str(), queryHeaderIndex.c_str(), par.threads, DBReader<size_t>::USE_INDEX | DBReader<size_t>::USE_DATA);
    queryHeaderDb.open(DBReader<size_t>::NOSORT);
    DBReader<size_t> * queryDB = &queryHeaderDb;
    DBReader<size_t> * targetDB = NULL;
    bool sameDB = (par.db2.compare(par.db1) == 0);
    const bool hasTargetDB = par.filenames.size() > 3;
    DBReader<size_t>::Index * qHeaderIndex = queryDB->getIndex();
    DBReader<size_t>::Index * tHeaderIndex = NULL;
    DBReader<size_t> *targetHeaderDb = NULL;

    if (hasTargetDB) {
        if (sameDB) {
            tHeaderIndex = qHeaderIndex;
            targetDB = queryDB;
        } else {
            int targetHeaderType = (targetNucs) ? IndexReader::SRC_HEADERS : IndexReader::HEADERS;
            targetHeaderType = (par.idxSeqSrc == 0) ? targetHeaderType : (par.idxSeqSrc == 1) ? IndexReader::HEADERS : IndexReader::SRC_HEADERS;
            const std::string targetHeaderData = par.db2 + resolveIndexReaderSuffix(par.db2, targetHeaderType);
            const std::string targetHeaderIndex = targetHeaderData + ".index";
            targetHeaderDb = new DBReader<size_t>(targetHeaderData.c_str(), targetHeaderIndex.c_str(), par.threads, DBReader<size_t>::USE_INDEX | DBReader<size_t>::USE_DATA);
            targetHeaderDb->open(DBReader<size_t>::NOSORT);
            tHeaderIndex = targetHeaderDb->getIndex();
            targetDB = targetHeaderDb;
        }
    }

    DBReader<size_t> *reader;
    if (hasTargetDB) {

        reader = new DBReader<size_t>(par.db3.c_str(), par.db3Index.c_str(), par.threads, DBReader<size_t>::USE_INDEX|DBReader<size_t>::USE_DATA);
    } else {

        reader = new DBReader<size_t>(par.db2.c_str(), par.db2Index.c_str(), par.threads, DBReader<size_t>::USE_INDEX|DBReader<size_t>::USE_DATA);
    }
    reader->open(DBReader<size_t>::LINEAR_ACCCESS);

    uint16_t extended = DBReader<size_t>::getExtendedDbtype(reader->getDbtype());
    bool needSET = false;
    std::map<size_t, std::string> qSetToSource, tSetToSource;
    if (extended & Parameters::DBTYPE_EXTENDED_SET) {
        needSET = true;
        std::map<unsigned int, std::string> qLookup = Util::readLookup((par.db1 + ".source"), false);
        std::map<unsigned int, std::string> tLookup = Util::readLookup((par.db2 + ".source"), false);
        qSetToSource.insert(qLookup.begin(), qLookup.end());
        tSetToSource.insert(tLookup.begin(), tLookup.end());
    }

    const std::string& dataFile = hasTargetDB ? par.db4 : par.db3;
    const std::string& indexFile = hasTargetDB ? par.db4Index : par.db3Index;
    const bool shouldCompress = par.dbOut == true && par.compressed == true;
    const int dbType = par.dbOut == true ? Parameters::DBTYPE_GENERIC_DB : Parameters::DBTYPE_OMIT_FILE;
    DBWriter writer(dataFile.c_str(), indexFile.c_str(), par.threads, shouldCompress, dbType);
    writer.open();

    const size_t targetColumn = (par.targetTsvColumn == 0) ? SIZE_T_MAX :  par.targetTsvColumn - 1;
#pragma omp parallel
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = (unsigned int) omp_get_thread_num();
#endif

        const char *columnPointer[255];
        char *dbKey = new char[par.maxSeqLen + 1];

        std::string outputBuffer;
        outputBuffer.reserve(10 * 1024);

#pragma omp for schedule(dynamic, 1000)
        for (size_t i = 0; i < reader->getSize(); ++i) {
            size_t queryKey = reader->getDbKey(i);
            size_t queryIndex = queryDB->getId(queryKey);

            char *headerData = queryDB->getData(queryIndex, thread_idx);
            if (headerData == NULL) {
                Debug(Debug::WARNING) << "Invalid header entry in query " << queryKey << "!\n";
                continue;
            }

            std::string queryHeader;
            if (needSET == true) {
                queryHeader = qSetToSource[queryKey];
            } else if (par.fullHeader) {
                queryHeader = "\"";
                queryHeader.append(headerData, qHeaderIndex[queryIndex].length - 2);
                queryHeader.append("\"");
            } else {
                queryHeader = Util::parseFastaHeader(headerData);
            }

            size_t entryIndex = 0;

            char *data = reader->getData(i, thread_idx);
            while (*data != '\0') {
                if(targetColumn != SIZE_T_MAX){
                    size_t foundElements = Util::getWordsOfLine(data, columnPointer, 255);
                    if (foundElements < targetColumn) {
                        Debug(Debug::WARNING) << "Not enough columns!" << "\n";
                        continue;
                    }
                    Util::parseKey(columnPointer[targetColumn], dbKey);
                }
                std::string targetAccession;
                if(targetColumn == SIZE_T_MAX){
                    targetAccession = "";
                } else if (hasTargetDB) {
                    size_t targetKey = strtoull(dbKey, NULL, 10);
                    size_t targetIndex = targetDB->getId(targetKey);
                    char *targetData = targetDB->getData(targetIndex, thread_idx);
                    if (targetData == NULL) {
                        Debug(Debug::WARNING) << "Invalid header entry in query " << queryKey << " and target " << targetKey << "!\n";
                        continue;
                    }
                    if(needSET == true) {
                        targetAccession = tSetToSource[targetKey];
                    } else if (par.fullHeader) {
                        targetAccession = "\"";
                        targetAccession.append(targetData, tHeaderIndex[targetIndex].length - 2);
                        targetAccession.append("\"");
                    } else {
                        targetAccession = Util::parseFastaHeader(targetData);
                    }
                } else {
                    targetAccession = dbKey;
                }

                if (par.firstSeqRepr && !entryIndex) {
                    queryHeader = targetAccession;
                }

                outputBuffer.append(queryHeader);
                outputBuffer.append("\t");
                outputBuffer.append(targetAccession);

                size_t offset = 0;
                if (targetColumn != 0) {
                    outputBuffer.append("\t");
                    offset = 0;
                } else {
                    offset = strlen(dbKey);
                }

                char *nextLine = Util::skipLine(data);
                outputBuffer.append(data + offset, (nextLine - (data + offset)) - 1);
                outputBuffer.append("\n");
                data = nextLine;
                entryIndex++;
            }
            writer.writeData(outputBuffer.c_str(), outputBuffer.length(), queryKey, thread_idx, par.dbOut);
            outputBuffer.clear();
        }
        delete[] dbKey;
    }
    writer.close(par.dbOut == false);

    if (par.dbOut == false) {
        if (hasTargetDB) {
            FileUtil::remove(par.db4Index.c_str());
        } else {
            FileUtil::remove(par.db3Index.c_str());
        }
    }

    reader->close();
    delete reader;
    if (targetHeaderDb != NULL) {
        targetHeaderDb->close();
        delete targetHeaderDb;
    }
    qSetToSource.clear();
    tSetToSource.clear();

    return EXIT_SUCCESS;
}
#undef SIZE_T_MAX
