//
// Created by lars on 08.06.15.
//

#ifndef MMSEQS_CLUSTERINGALGORITHMS_H
#define MMSEQS_CLUSTERINGALGORITHMS_H

#include <set>
#include <list>
#include <vector>
#include <unordered_map>

#include "DBReader.h"

class ClusteringAlgorithms {
public:
    ClusteringAlgorithms(DBReader<size_t>* seqDbr, DBReader<size_t>* alnDbr, int threads,int scoretype, size_t maxiterations);
    ~ClusteringAlgorithms();
    std::pair<size_t, size_t> * execute(int mode);
private:
    DBReader<size_t>* seqDbr;

    DBReader<size_t>* alnDbr;


    int threads;
    int scoretype;
//datastructures
    size_t maxClustersize;
    size_t dbSize;
    int * clustersizes;
    size_t* sorted_clustersizes;
    size_t* clusterid_to_arrayposition;
    size_t* borders_of_set;

//methods

    void initClustersizes();

    void removeClustersize(size_t clusterid);

    void decreaseClustersize(size_t clusterid);
//for connected component
    size_t maxiterations;


    void setCover(size_t **elementLookup, unsigned short ** elementScoreLookupTable,
                  size_t *assignedcluster, short *bestscore, size_t *offsets);

    void greedyIncremental(size_t **elementLookupTable, size_t *elementOffsets,
                           size_t n, size_t *assignedcluster) ;


    void greedyIncrementalLowMem(size_t *assignedcluster) ;


    void readInClusterData(size_t **elementLookupTable, size_t *&elements,
                           unsigned short **scoreLookupTable, unsigned short *&scores,
                           size_t *elementOffsets, size_t totalElementCount)  ;

};



#endif //MMSEQS_CLUSTERINGALGORITHMS_H
