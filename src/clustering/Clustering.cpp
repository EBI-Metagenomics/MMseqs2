#include "Clustering.h"
#include "ClusteringAlgorithms.h"
#include "Debug.h"
#include "Util.h"
#include "itoa.h"
#include "Timer.h"
#include "SequenceWeights.h"

Clustering::Clustering(const std::string &seqDB, const std::string &seqDBIndex,
                       const std::string &alnDB, const std::string &alnDBIndex,
                       const std::string &outDB, const std::string &outDBIndex,
                       const std::string &sequenceWeightFile,
                       size_t maxIteration, int similarityScoreType, int threads, int compressed) : maxIteration(maxIteration),
                                                               similarityScoreType(similarityScoreType),
                                                               threads(threads),
                                                               compressed(compressed),
                                                               outDB(outDB),
                                                               outDBIndex(outDBIndex) {

    seqDbr = new DBReader<size_t>(seqDB.c_str(), seqDBIndex.c_str(), threads, DBReader<size_t>::USE_INDEX);

    if (!sequenceWeightFile.empty()) {

        seqDbr->open(DBReader<size_t>::SORT_BY_ID);

        SequenceWeights *sequenceWeights = new SequenceWeights(sequenceWeightFile.c_str());
        float *localid2weight = new float[seqDbr->getSize()];
        for (size_t id = 0; id < seqDbr->getSize(); id++) {
            size_t key = seqDbr->getDbKey(id);
            localid2weight[id] = sequenceWeights->getWeightById(key);
        }
        seqDbr->sortIndex(localid2weight);
        delete[] localid2weight;
        delete sequenceWeights;

    } else
        seqDbr->open(DBReader<size_t>::SORT_BY_LENGTH);

    alnDbr = new DBReader<size_t>(alnDB.c_str(), alnDBIndex.c_str(), threads, DBReader<size_t>::USE_DATA|DBReader<size_t>::USE_INDEX);
    alnDbr->open(DBReader<size_t>::NOSORT);

}

Clustering::~Clustering() {
    delete seqDbr;
    delete alnDbr;
}


void Clustering::run(int mode) {
    Timer timer;
    DBWriter *dbw = new DBWriter(outDB.c_str(), outDBIndex.c_str(), 1, compressed, Parameters::DBTYPE_CLUSTER_RES);
    dbw->open();

    std::pair<size_t, size_t> * ret;
    ClusteringAlgorithms *algorithm = new ClusteringAlgorithms(seqDbr, alnDbr,
                                                               threads, similarityScoreType,
                                                               maxIteration);

    if (mode == Parameters::GREEDY) {
        Debug(Debug::INFO) << "Clustering mode: Greedy\n";
        ret = algorithm->execute(4);
    } else if (mode == Parameters::GREEDY_MEM) {
        Debug(Debug::INFO) << "Clustering mode: Greedy Low Mem\n";
        ret = algorithm->execute(4);
    } else if (mode == Parameters::SET_COVER) {
        Debug(Debug::INFO) << "Clustering mode: Set Cover\n";
        ret = algorithm->execute(1);
    } else if (mode == Parameters::CONNECTED_COMPONENT) {
        Debug(Debug::INFO) << "Clustering mode: Connected Component\n";
        ret = algorithm->execute(3);
    } else {
        Debug(Debug::ERROR) << "Wrong clustering mode!\n";
        EXIT(EXIT_FAILURE);
    }

    Timer timerWrite;

    size_t dbSize = alnDbr->getSize();
    size_t seqDbSize = seqDbr->getSize();
    size_t cluNum = (dbSize > 0) ? 1 : 0;
    for(size_t i = 1; i < dbSize; i++){
        cluNum += (ret[i].first != ret[i-1].first);
    }
    Debug(Debug::INFO) << "Total time: " << timer.lap() << "\n";
    Debug(Debug::INFO) << "\nSize of the sequence database: " << seqDbSize << "\n";
    Debug(Debug::INFO) << "Size of the alignment database: " << dbSize << "\n";
    Debug(Debug::INFO) << "Number of clusters: " << cluNum << "\n\n";

    Debug(Debug::INFO) << "Writing results ";
    writeData(dbw, ret, dbSize);
    Debug(Debug::INFO) << timerWrite.lap() << "\n";
    delete [] ret;
    delete algorithm;

    dbw->close(false, false);
    seqDbr->close();
    alnDbr->close();
    delete dbw;

}

void Clustering::writeData(DBWriter *dbw, const std::pair<size_t, size_t> * ret, size_t dbSize) {
    std::string resultStr;
    resultStr.reserve(1024*1024*1024);
    char buffer[32];
    size_t prevRepresentativeKey = SIZE_MAX;
    for(size_t i = 0; i < dbSize; i++){
        size_t currRepresentativeKey = ret[i].first;
        // write query key first
        if(prevRepresentativeKey != currRepresentativeKey) {
            if(prevRepresentativeKey != SIZE_MAX){ // skip first
                dbw->writeData(resultStr.c_str(), resultStr.length(), prevRepresentativeKey);
            }
            resultStr.clear();
            char *outpos = Itoa::u64toa_sse2(static_cast<uint64_t>(currRepresentativeKey), buffer);
            resultStr.append(buffer, (outpos - buffer - 1));
            resultStr.push_back('\n');
        }
        size_t memberKey = ret[i].second;
        if(memberKey != currRepresentativeKey){
            char * outpos = Itoa::u64toa_sse2(static_cast<uint64_t>(memberKey), buffer);
            resultStr.append(buffer, (outpos - buffer - 1) );
            resultStr.push_back('\n');
        }

        prevRepresentativeKey = currRepresentativeKey;
    }
    if(prevRepresentativeKey != SIZE_MAX){
        dbw->writeData(resultStr.c_str(), resultStr.length(), prevRepresentativeKey);
    }
}
