cimport cython
from cpython.mem cimport PyMem_Malloc, PyMem_Free
from libc.stdlib cimport malloc, free
import re

cimport cedlib

class NeedsAlphabetMapping(Exception):
    pass


def _map_ascii_string(s):
    """ Helper func to handle the bytes mapping in the case of ASCII strings."""
    if isinstance(s, bytes):
        return s
    elif isinstance(s, str):
        s_bytes = s.encode('utf-8')
        if len(s_bytes) == len(s):
            return s_bytes
    raise NeedsAlphabetMapping()


def _map_to_bytes(query, target, additional_equalities):
    """ Map hashable input values to single byte values.

    Example:
    In: query={12, 'ä'}, target='ööö', additional_equalities={'ä': 'ö'}
    Out: b'\x00\x01', b'\x02\x02\x02', additional_equalities={b'\x01': b'\x02'}
    """
    cdef bytes query_bytes
    cdef bytes target_bytes
    try:
        query_bytes = _map_ascii_string(query)
        target_bytes = _map_ascii_string(target)
    except NeedsAlphabetMapping:
        # Map elements of alphabet to chars from 0 up to 255, so that Edlib can work with them,
        # since C++ Edlib needs chars.
        alphabet = set(query).union(set(target))
        if len(alphabet) > 256:
            raise ValueError(
                "query and target combined have more than 256 unique values, "
                "this is not supported.")
        alphabet_to_byte_mapping = {
            c: idx.to_bytes(1, byteorder='big') for idx, c in enumerate(alphabet)
        }
        map_seq = lambda seq: b''.join(alphabet_to_byte_mapping[c] for c in seq)
        query_bytes = map_seq(query)
        target_bytes = map_seq(target)
        if additional_equalities is not None:
            additional_equalities = [
                (alphabet_to_byte_mapping[a].decode('utf-8'), alphabet_to_byte_mapping[b].decode('utf-8'))
                for a, b in additional_equalities
                if a in alphabet_to_byte_mapping and b in alphabet_to_byte_mapping]
    return query_bytes, target_bytes, additional_equalities


def align(query, target, mode="NW", task="distance", k=-1, additionalEqualities=None):
    """ Align query with target using edit distance.
    @param {str or bytes or iterable of hashable objects} query, combined with target must have no more
           than 256 unique values
    @param {str or bytes or iterable of hashable objects} target, combined with query must have no more
           than 256 unique values
    @param {string} mode  Optional. Alignment method do be used. Possible values are:
            - 'NW' for global (default)
            - 'HW' for infix
            - 'SHW' for prefix.
    @param {string} task  Optional. Tells edlib what to calculate. The less there is to calculate,
            the faster it is. Possible value are (from fastest to slowest):
            - 'distance' - find edit distance and end locations in target. Default.
            - 'locations' - find edit distance, end locations and start locations.
            - 'path' - find edit distance, start and end locations and alignment path.
    @param {int} k  Optional. Max edit distance to search for - the lower this value,
            the faster is calculation. Set to -1 (default) to have no limit on edit distance.
    @param {list} additionalEqualities  Optional.
            List of pairs of characters or hashable objects, where each pair defines two values as equal.
            This way you can extend edlib's definition of equality (which is that each character is equal only
            to itself).
            This can be useful e.g. when you want edlib to be case insensitive, or if you want certain
            characters to act as a wildcards.
            Set to None (default) if you do not want to extend edlib's default equality definition.
    @return Dictionary with following fields:
            {int} editDistance  Integer, -1 if it is larger than k.
            {int} alphabetLength Integer, length of unique characters in 'query' and 'target'
            {[(int, int)]} locations  List of locations, in format [(start, end)].
            {string} cigar  Cigar is a standard format for alignment path.
                Here we are using extended cigar format, which uses following symbols:
                Match: '=', Insertion to target: 'I', Deletion from target: 'D', Mismatch: 'X'.
                e.g. cigar of "5=1X1=1I" means "5 matches, 1 mismatch, 1 match, 1 insertion (to target)".
    """
    # Transform python sequences of hashables into c strings.
    cdef bytes query_bytes
    cdef bytes target_bytes
    query_bytes, target_bytes, additionalEqualities = _map_to_bytes(
            query, target, additionalEqualities)
    cdef char* cquery = query_bytes;
    cdef char* ctarget = target_bytes;

    # Build an edlib config object based on given parameters.
    cconfig = cedlib.edlibDefaultAlignConfig()

    if k is not None: cconfig.k = k

    if mode == 'NW': cconfig.mode = cedlib.EDLIB_MODE_NW
    if mode == 'HW': cconfig.mode = cedlib.EDLIB_MODE_HW
    if mode == 'SHW': cconfig.mode = cedlib.EDLIB_MODE_SHW

    if task == 'distance': cconfig.task = cedlib.EDLIB_TASK_DISTANCE
    if task == 'locations': cconfig.task = cedlib.EDLIB_TASK_LOC
    if task == 'path': cconfig.task = cedlib.EDLIB_TASK_PATH

    cdef bytes tmp_bytes;
    cdef char* tmp_cstring;
    cdef cedlib.EdlibEqualityPair* c_additionalEqualities = NULL
    if additionalEqualities is None:
        cconfig.additionalEqualities = NULL
        cconfig.additionalEqualitiesLength = 0
    else:
        c_additionalEqualities = <cedlib.EdlibEqualityPair*> PyMem_Malloc(len(additionalEqualities)
                                                                          * cython.sizeof(cedlib.EdlibEqualityPair))
        for i in range(len(additionalEqualities)):
            c_additionalEqualities[i].first = bytearray(additionalEqualities[i][0].encode('utf-8'))[0]
            c_additionalEqualities[i].second = bytearray(additionalEqualities[i][1].encode('utf-8'))[0]
        cconfig.additionalEqualities = c_additionalEqualities
        cconfig.additionalEqualitiesLength = len(additionalEqualities)

    # Run alignment -- need to get len before disabling the GIL
    query_len = len(query)
    target_len = len(target)
    with nogil:
        cresult = cedlib.edlibAlign(cquery, query_len, ctarget, target_len, cconfig)
    if c_additionalEqualities != NULL: PyMem_Free(c_additionalEqualities)

    if cresult.status == 1:
        raise Exception("There was an error.")

    # Build python dictionary with results from result object that edlib returned.
    locations = []
    if cresult.numLocations >= 0:
        for i in range(cresult.numLocations):
            locations.append((cresult.startLocations[i] if cresult.startLocations else None,
                              cresult.endLocations[i] if cresult.endLocations else None))
    cigar = None
    if cresult.alignment:
        ccigar = cedlib.edlibAlignmentToCigar(cresult.alignment, cresult.alignmentLength,
                                              cedlib.EDLIB_CIGAR_EXTENDED)
        if ccigar != NULL:
            cigar = (<bytes> ccigar).decode('UTF-8')
            # edlibAlignmentToCigar() returns memory owned by the caller.
            free(ccigar)
    result = {
        'editDistance': cresult.editDistance,
        'alphabetLength': cresult.alphabetLength,
        'locations': locations,
        'cigar': cigar
    }
    cedlib.edlibFreeAlignResult(cresult)

    return result


cdef dict _build_result_dict(cedlib.EdlibAlignResult cresult):
    """ Build the python result dictionary for one edlib result. """
    if cresult.status == 1:
        raise Exception("There was an error.")

    locations = []
    if cresult.numLocations >= 0:
        for i in range(cresult.numLocations):
            locations.append((cresult.startLocations[i] if cresult.startLocations else None,
                              cresult.endLocations[i] if cresult.endLocations else None))
    cigar = None
    if cresult.alignment:
        ccigar = cedlib.edlibAlignmentToCigar(cresult.alignment, cresult.alignmentLength,
                                              cedlib.EDLIB_CIGAR_EXTENDED)
        if ccigar != NULL:
            cigar = (<bytes> ccigar).decode('UTF-8')
            free(ccigar)
    return {
        'editDistance': cresult.editDistance,
        'alphabetLength': cresult.alphabetLength,
        'locations': locations,
        'cigar': cigar
    }


cdef list _build_all_edit_distances(const void* cbatch, Py_ssize_t n):
    """ Bulk build the editDistance list without creating one dict per result. """
    cdef Py_ssize_t i
    cdef list out = []
    for i in range(n):
        out.append(cedlib.edlibCompactBatchEditDistance(cbatch, <int> i))
    return out


cdef list _build_all_alphabet_lengths(const void* cbatch, Py_ssize_t n):
    cdef Py_ssize_t i
    cdef list out = []
    for i in range(n):
        out.append(cedlib.edlibCompactBatchAlphabetLength(cbatch, <int> i))
    return out


cdef list _build_all_locations(const void* cbatch, Py_ssize_t n):
    cdef Py_ssize_t i
    cdef int j, numLocations
    cdef bint hasStarts
    cdef const int* ptr
    cdef list out = []
    cdef list locs
    for i in range(n):
        numLocations = cedlib.edlibCompactBatchNumLocations(cbatch, <int> i)
        hasStarts = cedlib.edlibCompactBatchHasStartLocations(cbatch, <int> i) != 0
        ptr = cedlib.edlibCompactBatchLocations(cbatch, <int> i)
        locs = []
        if ptr != NULL:
            for j in range(numLocations):
                locs.append((ptr[2*j] if hasStarts else None, ptr[2*j+1]))
        out.append(locs)
    return out


cdef list _build_all_cigars(const void* cbatch, Py_ssize_t n):
    cdef Py_ssize_t i
    cdef int alignmentLength
    cdef const unsigned char* alignment
    cdef char* ccigar
    cdef list out = []
    for i in range(n):
        alignmentLength = 0
        alignment = cedlib.edlibCompactBatchAlignment(cbatch, <int> i, &alignmentLength)
        if alignment == NULL:
            out.append(None)
        else:
            with nogil:
                ccigar = cedlib.edlibAlignmentToCigar(alignment, alignmentLength, cedlib.EDLIB_CIGAR_EXTENDED)
            if ccigar == NULL:
                out.append(None)
            else:
                out.append((<bytes> ccigar).decode('UTF-8'))
                free(ccigar)
    return out


cdef dict _build_bulk_results(const void* cbatch, Py_ssize_t n, object task):
    """ Build a single dictionary holding whole result arrays. """
    cdef dict out = {
        'editDistance': _build_all_edit_distances(cbatch, n),
        'alphabetLength': _build_all_alphabet_lengths(cbatch, n),
        'locations': _build_all_locations(cbatch, n),
    }
    if task == 'path':
        out['cigar'] = _build_all_cigars(cbatch, n)
    else:
        out['cigar'] = [None] * n
    return out


cdef dict _build_compact_result_dict(const void* cbatch, int index):
    """ Build the python result dictionary from the compact batch storage. """
    cdef int numLocations = cedlib.edlibCompactBatchNumLocations(cbatch, index)
    cdef bint hasStarts = cedlib.edlibCompactBatchHasStartLocations(cbatch, index) != 0
    cdef const int* locationsPtr = cedlib.edlibCompactBatchLocations(cbatch, index)
    cdef int alignmentLength = 0
    cdef const unsigned char* alignment = cedlib.edlibCompactBatchAlignment(cbatch, index, &alignmentLength)
    cdef char* ccigar = NULL
    cdef int i
    locations = []
    if locationsPtr != NULL:
        for i in range(numLocations):
            locations.append((<object>locationsPtr[2 * i] if hasStarts else None,
                              <object>locationsPtr[2 * i + 1]))
    cigar = None
    if alignment != NULL:
        with nogil:
            ccigar = cedlib.edlibAlignmentToCigar(alignment, alignmentLength, cedlib.EDLIB_CIGAR_EXTENDED)
        if ccigar != NULL:
            cigar = (<bytes> ccigar).decode('UTF-8')
            free(ccigar)
    return {
        'editDistance': cedlib.edlibCompactBatchEditDistance(cbatch, index),
        'alphabetLength': cedlib.edlibCompactBatchAlphabetLength(cbatch, index),
        'locations': locations,
        'cigar': cigar
    }


cdef cedlib.EdlibAlignConfig _make_config(object mode, object task, object k,
                                          cedlib.EdlibEqualityPair* c_additionalEqualities,
                                          int additionalEqualitiesLength):
    cdef cedlib.EdlibAlignConfig cconfig = cedlib.edlibDefaultAlignConfig()
    if k is not None: cconfig.k = k
    if mode == 'NW': cconfig.mode = cedlib.EDLIB_MODE_NW
    if mode == 'HW': cconfig.mode = cedlib.EDLIB_MODE_HW
    if mode == 'SHW': cconfig.mode = cedlib.EDLIB_MODE_SHW
    if task == 'distance': cconfig.task = cedlib.EDLIB_TASK_DISTANCE
    if task == 'locations': cconfig.task = cedlib.EDLIB_TASK_LOC
    if task == 'path': cconfig.task = cedlib.EDLIB_TASK_PATH
    cconfig.additionalEqualities = c_additionalEqualities
    cconfig.additionalEqualitiesLength = additionalEqualitiesLength
    return cconfig


cdef cedlib.EdlibEqualityPair* _make_equalities(object additionalEqualities, int* length_):
    """ Convert additional equalities to a C array. Caller must PyMem_Free it. """
    cdef cedlib.EdlibEqualityPair* c_additionalEqualities = NULL
    length_[0] = 0
    if additionalEqualities is None:
        return NULL
    c_additionalEqualities = <cedlib.EdlibEqualityPair*> PyMem_Malloc(
            len(additionalEqualities) * cython.sizeof(cedlib.EdlibEqualityPair))
    if c_additionalEqualities == NULL and len(additionalEqualities) > 0:
        raise MemoryError()
    for i in range(len(additionalEqualities)):
        c_additionalEqualities[i].first = bytearray(additionalEqualities[i][0].encode('utf-8'))[0]
        c_additionalEqualities[i].second = bytearray(additionalEqualities[i][1].encode('utf-8'))[0]
    length_[0] = len(additionalEqualities)
    return c_additionalEqualities


def align_many(query, targets, mode="NW", task="distance", k=-1, additionalEqualities=None):
    """ Align one query against many targets in a single native call.

    This is equivalent to calling align(query, target, ...) for every target,
    but shares the per-call setup and the reusable working memory between the
    alignments, which makes it considerably faster for many short sequences.

    @param query  Query sequence, shared by all alignments.
    @param targets  Iterable of target sequences.
    @param mode, task, k, additionalEqualities  Same meaning as in align().
    @return List of result dictionaries, in the same order as targets, each one
            identical to the corresponding align(query, target, ...) result.
    """
    cdef list target_list = list(targets)
    return _align_batch_impl(None, query, target_list, mode, task, k, additionalEqualities)


def align_many_arrays(query, targets, mode="NW", task="distance", k=-1, additionalEqualities=None):
    """ Align one query against many targets, returning whole result arrays.

    Same alignments and same information as align_many(), but instead of a list
    of dictionaries it returns one dictionary whose values are lists with one
    entry per target (''cigar'' is omitted for tasks other than ''path'').
    This avoids building one dictionary per alignment, which matters when the
    number of targets is large. The per-target values are identical to the
    corresponding keys of the dictionaries returned by align_many().
    """
    cdef list target_list = list(targets)
    bulk = {}
    _align_batch_impl(None, query, target_list, mode, task, k, additionalEqualities, bulk)
    return bulk


def align_batch_arrays(queries, targets, mode="NW", task="distance", k=-1, additionalEqualities=None):
    """ Align many pairs, returning whole result arrays.

    Same alignments and same information as align_batch(), but returns one
    dictionary whose values are lists with one entry per pair (''cigar'' is
    omitted for tasks other than ''path'').
    """
    cdef list query_list = list(queries)
    cdef list target_list = list(targets)
    if len(query_list) != len(target_list):
        raise ValueError("queries and targets must have the same length.")
    bulk = {}
    _align_batch_impl(query_list, None, target_list, mode, task, k, additionalEqualities, bulk)
    return bulk


def align_batch(queries, targets, mode="NW", task="distance", k=-1, additionalEqualities=None):
    """ Align many pairs of sequences in a single native call.

    This is equivalent to calling align(queries[i], targets[i], ...) for every
    index i, but shares the per-call setup and the reusable working memory
    between the alignments, which makes it considerably faster for many short
    sequences.

    @param queries  Iterable of query sequences.
    @param targets  Iterable of target sequences, same length as queries.
    @param mode, task, k, additionalEqualities  Same meaning as in align().
    @return List of result dictionaries, in the same order as the input pairs,
            each one identical to the corresponding align() result.
    """
    cdef list query_list = list(queries)
    cdef list target_list = list(targets)
    if len(query_list) != len(target_list):
        raise ValueError("queries and targets must have the same length.")
    return _align_batch_impl(query_list, None, target_list, mode, task, k, additionalEqualities)


cdef inline object _as_bytes_fast(object s):
    """ Map an ASCII string or bytes to bytes, raising NeedsAlphabetMapping otherwise. """
    cdef bytes s_bytes
    if type(s) is bytes:
        return s
    if type(s) is str:
        s_bytes = (<str>s).encode('utf-8')
        if len(s_bytes) == len(s):
            return s_bytes
    raise NeedsAlphabetMapping()


cdef list _align_batch_impl(list queries, object shared_query, list targets,
                            object mode, object task, object k,
                            object additionalEqualities, object bulk=None):
    cdef Py_ssize_t n = len(targets)
    cdef Py_ssize_t i
    cdef list query_bytes_list = []
    cdef list target_bytes_list = []
    cdef object shared_bytes = None
    cdef list fallback = None

    if n == 0:
        if bulk is not None:
            bulk['editDistance'] = []
            bulk['alphabetLength'] = []
            bulk['locations'] = []
            bulk['cigar'] = []
        return []

    # Fast path: plain ASCII strings or bytes are mapped to themselves, exactly
    # like align() does. Anything else needs the per-pair alphabet mapping,
    # whose byte assignment depends on both sequences of that pair.
    try:
        if queries is None:
            shared_bytes = _as_bytes_fast(shared_query)
            for i in range(n):
                target_bytes_list.append(_as_bytes_fast(targets[i]))
        else:
            for i in range(n):
                query_bytes_list.append(_as_bytes_fast(queries[i]))
                target_bytes_list.append(_as_bytes_fast(targets[i]))
    except NeedsAlphabetMapping:
        # Per-pair alphabet mapping is required; fall back to single calls,
        # keeping the same return shape.
        if queries is None:
            fallback = [align(shared_query, target, mode=mode, task=task, k=k,
                              additionalEqualities=additionalEqualities) for target in targets]
        else:
            fallback = [align(queries[i], targets[i], mode=mode, task=task, k=k,
                              additionalEqualities=additionalEqualities) for i in range(n)]
        if bulk is None:
            return fallback
        for key in ('editDistance', 'alphabetLength', 'locations', 'cigar'):
            bulk[key] = [result[key] for result in fallback]
        return []

    cdef cedlib.EdlibEqualityPair* c_additionalEqualities = NULL
    cdef int additionalEqualitiesLength = 0
    cdef cedlib.EdlibAlignConfig cconfig
    cdef char** cqueries = NULL
    cdef char** ctargets = NULL
    cdef int* cqueryLengths = NULL
    cdef int* ctargetLengths = NULL
    cdef void* cbatch = NULL
    cdef bytes qbytes
    cdef bytes tbytes
    cdef list results = []

    try:
        if additionalEqualities is not None:
            c_additionalEqualities = _make_equalities(additionalEqualities, &additionalEqualitiesLength)
        cconfig = _make_config(mode, task, k, c_additionalEqualities, additionalEqualitiesLength)

        cqueries = <char**> PyMem_Malloc(n * sizeof(char*))
        ctargets = <char**> PyMem_Malloc(n * sizeof(char*))
        cqueryLengths = <int*> PyMem_Malloc(n * sizeof(int))
        ctargetLengths = <int*> PyMem_Malloc(n * sizeof(int))
        if cqueries == NULL or ctargets == NULL or cqueryLengths == NULL or ctargetLengths == NULL:
            raise MemoryError()

        if queries is None:
            # One query shared by all alignments: point every entry at it.
            qbytes = shared_bytes
            for i in range(n):
                cqueries[i] = <char*> qbytes
                cqueryLengths[i] = len(qbytes)
                tbytes = target_bytes_list[i]
                ctargets[i] = <char*> tbytes
                ctargetLengths[i] = len(tbytes)
        else:
            for i in range(n):
                qbytes = query_bytes_list[i]
                tbytes = target_bytes_list[i]
                cqueries[i] = <char*> qbytes
                cqueryLengths[i] = len(qbytes)
                ctargets[i] = <char*> tbytes
                ctargetLengths[i] = len(tbytes)

        # Use the compact representation: it stores all results in a few flat
        # arrays, so the native peak memory does not grow with per-result
        # bookkeeping, and the dictionaries below are built one at a time.
        with nogil:
            if queries is None:
                cbatch = cedlib.edlibAlignManyCompact(<char*> cqueries[0], cqueryLengths[0],
                                                      <const char* const*> ctargets,
                                                      <const int*> ctargetLengths,
                                                      <int> n, cconfig)
            else:
                cbatch = cedlib.edlibAlignBatchCompact(<const char* const*> cqueries,
                                                       <const int*> cqueryLengths,
                                                       <const char* const*> ctargets,
                                                       <const int*> ctargetLengths,
                                                       <int> n, cconfig)

        if cbatch == NULL:
            raise MemoryError()

        for i in range(n):
            if cedlib.edlibCompactBatchStatus(cbatch, <int> i) == 1:
                raise Exception("There was an error.")

        # Build result dictionaries from the compact storage, one at a time, so
        # native memory and Python objects for the whole batch never coexist.
        if bulk is not None:
            bulk.update(_build_bulk_results(cbatch, n, task))
        else:
            for i in range(n):
                results.append(_build_compact_result_dict(cbatch, <int> i))
    finally:
        if cbatch != NULL:
            cedlib.edlibFreeCompactBatch(cbatch)
        if cqueries != NULL: PyMem_Free(cqueries)
        if ctargets != NULL: PyMem_Free(ctargets)
        if cqueryLengths != NULL: PyMem_Free(cqueryLengths)
        if ctargetLengths != NULL: PyMem_Free(ctargetLengths)
        if c_additionalEqualities != NULL: PyMem_Free(c_additionalEqualities)

    return results


def getNiceAlignment(alignResult, query, target, gapSymbol="-"):
    """ Output alignments from align() in NICE format
    @param {dictionary} alignResult, output of the method align() 
        NOTE: The method align() requires the argument task="path"
    @param {string} query, the exact query used for alignResult
    @param {string} target, the exact target used for alignResult
    @param {string} gapSymbol, default "-"
        String used to represent gaps in the alignment between query and target
    @return Alignment in NICE format, which is human-readable visual representation of how the query and target align to each other. 
        e.g., for "telephone" and "elephant", it would look like:
           telephone
            |||||.|.
           -elephant
        It is represented as dictionary with following fields:
          - {string} query_aligned
          - {string} matched_aligned ('|' for match, '.' for mismatch, ' ' for insertion/deletion)
          - {string} target_aligned
        Normally you will want to print these three in order above joined with newline character.
    """
    if type(alignResult) is not dict:
        raise Exception("The object alignResult is expected to be a python dictionary. Please check the input alignResult.")

    if 'locations' not in alignResult.keys():
        raise Exception("The object alignResult is expected to contain a field 'locations'. Please check the input alignResult.")

    target_pos = alignResult["locations"][0][0]
    if target_pos == None:
        target_pos = 0
    query_pos = 0 ## 0-indexed
    target_aln = match_aln = query_aln = ""

    if 'cigar' not in alignResult.keys():
        raise Exception("The object alignResult is expected to contain a CIGAR string. Please check the input alignResult.")

    cigar = alignResult["cigar"]

    if alignResult["cigar"] == '' or alignResult["cigar"] == None:
        raise Exception("The object alignResult contains an empty CIGAR string. Users must run align() with task='path'. Please check the input alignResult.")        

    ###
    ## cigar parsing, motivated by yech1990: https://github.com/Martinsos/edlib/issues/127
    ##
    ## 'num_occurences' == Number of occurrences of the alignment operation
    ## 'alignment_operation' == Cigar symbol/code that represent an alignment operation
    ## 
    for num_occurrences, alignment_operation in re.findall("(\d+)(\D)", cigar):
        num_occurrences = int(num_occurrences)
        if alignment_operation == "=":
            target_aln += target[target_pos : target_pos + num_occurrences]
            target_pos += num_occurrences
            query_aln += query[query_pos : query_pos + num_occurrences]
            query_pos += num_occurrences
            match_aln += "|" * num_occurrences
        elif alignment_operation == "X":
            target_aln += target[target_pos : target_pos + num_occurrences]
            target_pos += num_occurrences
            query_aln += query[query_pos : query_pos + num_occurrences]
            query_pos += num_occurrences
            match_aln += "." * num_occurrences
        elif alignment_operation == "D":
            target_aln += target[target_pos : target_pos + num_occurrences]
            target_pos += num_occurrences
            query_aln += gapSymbol * num_occurrences
            query_pos += 0
            match_aln +=gapSymbol * num_occurrences
        elif alignment_operation == "I":
            target_aln += gapSymbol * num_occurrences
            target_pos += 0
            query_aln += query[query_pos : query_pos + num_occurrences]
            query_pos += num_occurrences
            match_aln += gapSymbol * num_occurrences
        else:
            raise Exception("The CIGAR string from alignResult contains a symbol not '=', 'X', 'D', 'I'. Please check the validity of alignResult and alignResult.cigar")

    alignments = {
        'query_aligned': query_aln,
        'matched_aligned': match_aln,
        'target_aligned': target_aln
    }

    return alignments


