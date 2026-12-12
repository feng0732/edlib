cdef extern from "edlib.h" nogil:

     ctypedef enum EdlibAlignMode: EDLIB_MODE_NW, EDLIB_MODE_SHW, EDLIB_MODE_HW
     ctypedef enum EdlibAlignTask: EDLIB_TASK_DISTANCE, EDLIB_TASK_LOC, EDLIB_TASK_PATH
     ctypedef enum EdlibCigarFormat: EDLIB_CIGAR_STANDARD, EDLIB_CIGAR_EXTENDED

     ctypedef struct EdlibEqualityPair:
         char first
         char second

     ctypedef struct EdlibAlignConfig:
         int k
         EdlibAlignMode mode
         EdlibAlignTask task
         const EdlibEqualityPair* additionalEqualities
         int additionalEqualitiesLength

     EdlibAlignConfig edlibNewAlignConfig(int k, EdlibAlignMode mode, EdlibAlignTask task,
                                          const EdlibEqualityPair* additionalEqualities,
                                          int additionalEqualitiesLength)
     EdlibAlignConfig edlibDefaultAlignConfig()

     ctypedef struct EdlibAlignResult:
         int status
         int editDistance
         int* endLocations
         int* startLocations
         int numLocations
         unsigned char* alignment
         int alignmentLength
         int alphabetLength

     void edlibFreeAlignResult(EdlibAlignResult result)

     EdlibAlignResult edlibAlign(const char* query, int queryLength,
                                 const char* target, int targetLength,
                                 const EdlibAlignConfig config)

     EdlibAlignResult* edlibAlignBatch(const char* const* queries, const int* queryLengths,
                                       const char* const* targets, const int* targetLengths,
                                       int numAlignments, EdlibAlignConfig config)

     EdlibAlignResult* edlibAlignMany(const char* query, int queryLength,
                                      const char* const* targets, const int* targetLengths,
                                      int numTargets, EdlibAlignConfig config)

     void edlibFreeAlignResults(EdlibAlignResult* results, int numResults)

     void* edlibAlignBatchCompact(const char* const* queries, const int* queryLengths,
                                  const char* const* targets, const int* targetLengths,
                                  int numAlignments, EdlibAlignConfig config)
     void* edlibAlignManyCompact(const char* query, int queryLength,
                                 const char* const* targets, const int* targetLengths,
                                 int numTargets, EdlibAlignConfig config)
     int edlibCompactBatchNumResults(const void* batch)
     int edlibCompactBatchStatus(const void* batch, int index)
     int edlibCompactBatchEditDistance(const void* batch, int index)
     int edlibCompactBatchAlphabetLength(const void* batch, int index)
     int edlibCompactBatchNumLocations(const void* batch, int index)
     const int* edlibCompactBatchLocations(const void* batch, int index)
     int edlibCompactBatchHasStartLocations(const void* batch, int index)
     const unsigned char* edlibCompactBatchAlignment(const void* batch, int index, int* alignmentLength)
     void edlibFreeCompactBatch(void* batch)

     char* edlibAlignmentToCigar(const unsigned char* alignment, int alignmentLength, EdlibCigarFormat cigarFormat)
