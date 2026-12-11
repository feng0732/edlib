cimport cython
from cpython.mem cimport PyMem_Malloc, PyMem_Free
from cpython.bytes cimport PyBytes_FromStringAndSize, PyBytes_AS_STRING
from cpython.unicode cimport (
    PyUnicode_GET_LENGTH, PyUnicode_KIND, PyUnicode_DATA, PyUnicode_READ)
from cpython.long cimport PyLong_Check, PyLong_AsLongLongAndOverflow
from cpython.exc cimport PyErr_Occurred, PyErr_Clear
from cpython.object cimport PyObject
from cpython.sequence cimport (
    PySequence_Fast, PySequence_Fast_GET_SIZE, PySequence_Fast_ITEMS)
from libc.stdint cimport int64_t, uint64_t, uint8_t
import re

cimport cedlib

cdef int MAX_ALPHABET_SIZE = 256
cdef int TABLE_SIZE = 1024
cdef int TABLE_MASK = 1023


class NeedsAlphabetMapping(Exception):
    pass


cdef inline int _tbl_find_or_insert(int64_t* keys, char* used, uint8_t* vals,
                                    int64_t key, int* count) except -1:
    """ Look up key in the small open-addressing table, inserting it if absent.

    Returns the slot holding the key. Raises ValueError if adding the key would
    make the alphabet larger than MAX_ALPHABET_SIZE.
    """
    cdef uint64_t h = <uint64_t>key
    cdef int slot
    cdef int probes = 0
    h *= <uint64_t>0x9E3779B97F4A7C15
    h ^= h >> 29
    slot = <int>(h & TABLE_MASK)
    while used[slot]:
        if keys[slot] == key:
            return slot
        slot = (slot + 1) & TABLE_MASK
        probes += 1
        if probes > TABLE_SIZE:
            break
    if count[0] >= MAX_ALPHABET_SIZE:
        raise ValueError(
            "query and target combined have more than 256 unique values, "
            "this is not supported.")
    keys[slot] = key
    used[slot] = 1
    vals[slot] = <uint8_t>count[0]
    count[0] += 1
    return slot


cdef bytes _unicode_seq_to_bytes(str s, int64_t* keys, char* used,
                                 uint8_t* vals, int* count):
    """ Map a str to bytes by replacing each code point with its alphabet index. """
    cdef Py_ssize_t n = PyUnicode_GET_LENGTH(s)
    cdef bytes out = PyBytes_FromStringAndSize(NULL, n)
    if out is None:
        raise MemoryError()
    cdef char* data = PyBytes_AS_STRING(out)
    cdef int kind = PyUnicode_KIND(s)
    cdef void* udata = PyUnicode_DATA(s)
    cdef Py_ssize_t i
    cdef int slot
    for i in range(n):
        slot = _tbl_find_or_insert(keys, used, vals,
                                   <int64_t>PyUnicode_READ(kind, udata, i), count)
        data[i] = <char>vals[slot]
    return out


cdef object _int_seq_to_bytes(object seq, int64_t* keys, char* used,
                              uint8_t* vals, int* count):
    """ Map a sequence of Python ints to bytes, sharing the alphabet table.

    Returns None if an element is not an int or does not fit into int64; the
    caller then falls back to the generic (Python dict based) mapping.
    """
    cdef Py_ssize_t n = PySequence_Fast_GET_SIZE(seq)
    cdef bytes out = PyBytes_FromStringAndSize(NULL, n)
    if out is None:
        raise MemoryError()
    cdef char* data = PyBytes_AS_STRING(out)
    cdef PyObject** items = PySequence_Fast_ITEMS(seq)
    cdef Py_ssize_t i
    cdef int slot
    cdef int overflow
    cdef int64_t key
    cdef object obj
    for i in range(n):
        obj = <object>items[i]
        if not PyLong_Check(obj):
            return None
        overflow = 0
        key = PyLong_AsLongLongAndOverflow(obj, &overflow)
        if overflow != 0:
            if PyErr_Occurred():
                PyErr_Clear()
            return None
        slot = _tbl_find_or_insert(keys, used, vals, key, count)
        data[i] = <char>vals[slot]
    return out


cdef tuple _map_unicode_pair(str query, str target, bint want_lookup):
    """ Map two str sequences, sharing one alphabet, to bytes.

    The returned mapping translates a one-character str to its byte index, which
    is what additional equalities are expressed in.
    """
    cdef int64_t keys[1024]
    cdef char used[1024]
    cdef uint8_t vals[1024]
    cdef int count = 0
    cdef int i
    for i in range(TABLE_SIZE):
        used[i] = 0
    cdef bytes query_bytes = _unicode_seq_to_bytes(query, keys, used, vals, &count)
    cdef bytes target_bytes = _unicode_seq_to_bytes(target, keys, used, vals, &count)
    cdef dict mapping
    if want_lookup:
        mapping = {}
        for i in range(TABLE_SIZE):
            if used[i]:
                mapping[chr(keys[i])] = <int>vals[i]
    else:
        mapping = None
    return query_bytes, target_bytes, 1, mapping


cdef object _map_int_pair(object query, object target, bint want_lookup):
    """ Map two int sequences, sharing one alphabet, to bytes.

    Returns None if either sequence is not a sequence of ints, in which case the
    caller falls back to the generic mapping.
    """
    cdef int64_t keys[1024]
    cdef char used[1024]
    cdef uint8_t vals[1024]
    cdef int count = 0
    cdef int i
    for i in range(TABLE_SIZE):
        used[i] = 0
    cdef object query_bytes = _int_seq_to_bytes(query, keys, used, vals, &count)
    if query_bytes is None:
        return None
    cdef object target_bytes = _int_seq_to_bytes(target, keys, used, vals, &count)
    if target_bytes is None:
        return None
    cdef dict mapping
    if want_lookup:
        mapping = {}
        for i in range(TABLE_SIZE):
            if used[i]:
                mapping[keys[i]] = <int>vals[i]
    else:
        mapping = None
    return query_bytes, target_bytes, 2, mapping


def _symbol_to_byte(sym):
    """ Translate a symbol to its byte value for byte/ASCII based alignments. """
    if isinstance(sym, int):
        if 0 <= sym <= 255:
            return sym
        return None
    if isinstance(sym, (bytes, bytearray)):
        if len(sym) == 1:
            return sym[0]
        return None
    if isinstance(sym, str) and len(sym) == 1:
        cp = ord(sym)
        if cp <= 127:
            return cp
    return None


def _map_ascii_like(s):
    """ Return s as bytes if it uses one byte per symbol, otherwise None. """
    if isinstance(s, bytes):
        return s if type(s) is bytes else bytes(s)
    if isinstance(s, bytearray):
        return bytes(s)
    if isinstance(s, str):
        if s.isascii():
            return s.encode('ascii')
    return None


def _map_generic(query, target):
    """ Map arbitrary hashable symbols to bytes using a Python dict. """
    if not isinstance(query, (str, bytes, bytearray, list, tuple, range)):
        query = list(query)
    if not isinstance(target, (str, bytes, bytearray, list, tuple, range)):
        target = list(target)
    alphabet = set(query)
    alphabet.update(target)
    if len(alphabet) > MAX_ALPHABET_SIZE:
        raise ValueError(
            "query and target combined have more than 256 unique values, "
            "this is not supported.")
    alphabet_to_byte_mapping = {
        c: idx for idx, c in enumerate(alphabet)
    }
    query_bytes = bytes(map(alphabet_to_byte_mapping.__getitem__, query))
    target_bytes = bytes(map(alphabet_to_byte_mapping.__getitem__, target))
    return query_bytes, target_bytes, 3, alphabet_to_byte_mapping


def _map_to_bytes(query, target, bint want_lookup):
    """ Map hashable input values to single byte values.

    Returns (query_bytes, target_bytes, kind, lookup), where kind describes how
    symbols were mapped (0 = identity on bytes, 1 = code points, 2 = ints) and
    lookup maps the original symbols to their byte value. lookup is None when
    it was not requested; it is only needed to translate additional equalities.

    Example:
    In: query={12, 'ä'}, target='ööö'
    Out: b'\x00\x01', b'\x02\x02\x02', 1, {'12': 0, 'ä': 1, 'ö': 2}
    """
    # Fast path: bytes and ASCII strings already use one byte per symbol.
    query_ascii = _map_ascii_like(query)
    target_ascii = _map_ascii_like(target)
    if query_ascii is not None and target_ascii is not None:
        return query_ascii, target_ascii, 0, None

    # Non-ASCII text: map code points to byte values in C.
    if isinstance(query, str) and isinstance(target, str):
        if type(query) is not str:
            query = str(query)
        if type(target) is not str:
            target = str(target)
        return _map_unicode_pair(query, target, want_lookup)

    # Sequences of integers: if every value already fits in a byte, the
    # identity mapping is a valid bijection on the alphabet and bytes() is the
    # fastest way to get there. Restrict this to real sequences: bytes() would
    # consume a one-shot iterator and also accept non-int iterables by accident.
    if isinstance(query, (list, tuple, range)) and \
            isinstance(target, (list, tuple, range)):
        try:
            query_bytes = bytes(query)
            target_bytes = bytes(target)
            return query_bytes, target_bytes, 0, None
        except (TypeError, ValueError):
            pass

    if not isinstance(query, (str, bytes, bytearray)) and \
            not isinstance(target, (str, bytes, bytearray)):
        query_fast = target_fast = None
        try:
            query_fast = PySequence_Fast(query, "query is expected to be a sequence")
        except TypeError:
            pass
        try:
            target_fast = PySequence_Fast(target, "target is expected to be a sequence")
        except TypeError:
            pass
        if query_fast is not None and target_fast is not None:
            mapped = _map_int_pair(query_fast, target_fast, want_lookup)
            if mapped is not None:
                return mapped
            return _map_generic(query_fast, target_fast)

    return _map_generic(query, target)


def _resolve_equalities(additionalEqualities, kind, lookup):
    """ Translate caller-provided equality pairs into byte index pairs. """
    if additionalEqualities is None:
        return None
    resolved = []
    for pair in additionalEqualities:
        a, b = pair[0], pair[1]
        if kind == 0:
            va = _symbol_to_byte(a)
            vb = _symbol_to_byte(b)
        elif kind == 1:
            va = _resolve_unicode_symbol(a, lookup)
            vb = _resolve_unicode_symbol(b, lookup)
        elif kind == 2:
            va = lookup.get(a) if isinstance(a, int) else None
            vb = lookup.get(b) if isinstance(b, int) else None
        else:
            try:
                va = lookup.get(a)
                vb = lookup.get(b)
            except TypeError:
                va = vb = None
        if va is not None and vb is not None:
            resolved.append((va, vb))
    return resolved


def _resolve_unicode_symbol(sym, lookup):
    if isinstance(sym, str):
        if len(sym) == 1:
            return lookup.get(sym)
        return None
    if isinstance(sym, int):
        try:
            return lookup.get(chr(sym))
        except (ValueError, TypeError):
            return None
    return None


cdef inline int _to_signed_char(int value):
    """ Convert a 0..255 byte value into the equivalent signed char value. """
    if value > 127:
        return value - 256
    return value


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
    want_lookup = additionalEqualities is not None
    query_bytes, target_bytes, mapping_kind, lookup = _map_to_bytes(
            query, target, want_lookup)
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

    cdef cedlib.EdlibEqualityPair* c_additionalEqualities = NULL
    resolvedEqualities = _resolve_equalities(additionalEqualities, mapping_kind, lookup)
    if resolvedEqualities is None or len(resolvedEqualities) == 0:
        cconfig.additionalEqualities = NULL
        cconfig.additionalEqualitiesLength = 0
    else:
        c_additionalEqualities = <cedlib.EdlibEqualityPair*> PyMem_Malloc(len(resolvedEqualities)
                                                                          * cython.sizeof(cedlib.EdlibEqualityPair))
        for i in range(len(resolvedEqualities)):
            # EdlibEqualityPair stores bytes in a plain (possibly signed) char,
            # so wrap the 0..255 alphabet index into the signed char range.
            c_additionalEqualities[i].first = <char>_to_signed_char(resolvedEqualities[i][0])
            c_additionalEqualities[i].second = <char>_to_signed_char(resolvedEqualities[i][1])
        cconfig.additionalEqualities = c_additionalEqualities
        cconfig.additionalEqualitiesLength = len(resolvedEqualities)

    # Run alignment -- need to get len before disabling the GIL
    query_len = len(query_bytes)
    target_len = len(target_bytes)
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
        cigar = <bytes> ccigar
        cigar = cigar.decode('UTF-8')
    result = {
        'editDistance': cresult.editDistance,
        'alphabetLength': cresult.alphabetLength,
        'locations': locations,
        'cigar': cigar
    }
    cedlib.edlibFreeAlignResult(cresult)

    return result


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


