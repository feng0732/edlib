import sys
import edlib

testFailed = False

result = edlib.align("telephone", "elephant")
if not (result and result["editDistance"] == 3):
    testFailed = True

result = edlib.align(b"telephone", b"elephant")
if not (result and result["editDistance"] == 3):
    testFailed = True

# Additional equalities.
result = edlib.align("ACTG", "CACTRT", mode="HW", task="path", additionalEqualities=[("R", "A"), ("R", "G")])
if not (result and result["editDistance"] == 0):
    testFailed = True

# Nice alignment.
resultNW = edlib.align(query="TAAGGATGGTCCCATTC", target="AAGGGGTCTCATATC", mode="NW", task="path")
test_getNiceNW = edlib.getNiceAlignment(resultNW, query="TAAGGATGGTCCCATTC", target="AAGGGGTCTCATATC")
if not (len(test_getNiceNW['query_aligned']) == 18 and len(test_getNiceNW['target_aligned'])==18):
    testFailed = True
if not (test_getNiceNW['query_aligned'] == 'TAAGGATGGTCCCAT-TC'):
        testFailed = True
if not (test_getNiceNW['matched_aligned'] == '-||||--||||.|||-||'):
        testFailed = True
if not (test_getNiceNW['target_aligned'] == '-AAGG--GGTCTCATATC'):
        testFailed = True

resultHW = edlib.align(query="TAAGGATGGTCCCATTC", target="AAGGGGTCTCATATC", mode="HW", task="path")
test_getNiceHW = edlib.getNiceAlignment(resultHW, query="TAAGGATGGTCCCATTC", target="AAGGGGTCTCATATC")
if not (len(test_getNiceHW['query_aligned']) == 18 and len(test_getNiceHW['target_aligned'])==18):
    testFailed = True
if not (test_getNiceHW['query_aligned'] == 'TAAGGATGGTCCCAT-TC'):
        testFailed = True
if not (test_getNiceHW['matched_aligned'] == '-||||--||||.|||-||'):
        testFailed = True
if not (test_getNiceHW['target_aligned'] == '-AAGG--GGTCTCATATC'):
        testFailed = True

resultSHW = edlib.align(query="TAAGGATGGTCCCATTC", target="AAGGGGTCTCATATC", mode="SHW", task="path")
test_getNiceSHW = edlib.getNiceAlignment(resultSHW, query="TAAGGATGGTCCCATTC", target="AAGGGGTCTCATATC")
if not (len(test_getNiceSHW['query_aligned']) == 18 and len(test_getNiceSHW['target_aligned'])==18):
    testFailed = True
if not (test_getNiceSHW['query_aligned'] == 'TAAGGATGGTCCCAT-TC'):
        testFailed = True
if not (test_getNiceSHW['matched_aligned'] == '-||||--||||.|||-||'):
        testFailed = True
if not (test_getNiceSHW['target_aligned'] == '-AAGG--GGTCTCATATC'):
        testFailed = True

result_taskDistance = edlib.align(query="TAAGGATGGTCCCATTC", target="AAGGGGTCTCATATC", mode="NW", task="distance")
if not (result_taskDistance["cigar"] == None):
    testFailed = True

# Empty characters.
result = edlib.align("", "elephant")
testFailed = testFailed or (not (result and result["editDistance"] == 8))
result = edlib.align("telephone", "")
testFailed = testFailed or (not (result and result["editDistance"] == 9))
result = edlib.align("", "elephant", mode="HW")
testFailed = testFailed or (not (result and result["editDistance"] == 0))
result = edlib.align("telephone", "", mode="HW")
testFailed = testFailed or (not (result and result["editDistance"] == 9))
result = edlib.align("", "elephant", mode="SHW")
testFailed = testFailed or (not (result and result["editDistance"] == 0))
result = edlib.align("telephone", "", mode="SHW")
testFailed = testFailed or (not (result and result["editDistance"] == 9))

# Unicode characters
result = edlib.align("ты милая", "ты гений")
testFailed = testFailed or (not (result and result["editDistance"] == 5 and result["alphabetLength"] == 12))

# Long alphabet.
long_alphabet = ''.join([chr(idx) for idx in range(1, 257)])
long_seq1 = long_alphabet * 3
long_seq2 = long_alphabet + long_alphabet[::-1] + long_alphabet
result = edlib.align(long_seq1, long_seq2)
testFailed = testFailed or (not (result and result["editDistance"] == 256))

# Non-ASCII text and integer sequences must match the equivalent ASCII input.
import random
random.seed(42)
_ascii = ''.join(random.choice("ACGT") for _ in range(400))
_target_ascii = ''.join(random.choice("ACGT") for _ in range(400))
_trans = str.maketrans("ACGT", "абвг")
_int_map = {"A": 10, "C": 20, "G": 30, "T": 40}
for task in ("distance", "locations", "path"):
    base = edlib.align(_ascii, _target_ascii, task=task)
    uni = edlib.align(_ascii.translate(_trans), _target_ascii.translate(_trans), task=task)
    ints = edlib.align([_int_map[c] for c in _ascii],
                       [_int_map[c] for c in _target_ascii], task=task)
    for other in (uni, ints):
        testFailed = testFailed or (other["editDistance"] != base["editDistance"])
        testFailed = testFailed or (other["alphabetLength"] != base["alphabetLength"])
        testFailed = testFailed or (other["cigar"] != base["cigar"])
        testFailed = testFailed or (other["locations"] != base["locations"])

# Additional equalities on non-ASCII inputs and large alphabets.
result = edlib.align("äöüß", "ößüä", task="path", additionalEqualities=[("ä", "ö")])
testFailed = testFailed or (not (result and result["editDistance"] == 2))
big_alpha = ''.join(chr(0x400 + i) for i in range(200))
result = edlib.align(big_alpha, big_alpha[::-1], task="path",
                     additionalEqualities=[(big_alpha[0], big_alpha[1])])
testFailed = testFailed or (not (result and result["editDistance"] == 200))

# Exactly 256 symbols work, both as text and as integers; 257 raise ValueError.
alpha256 = ''.join(chr(0x1000 + i) for i in range(256))
result = edlib.align(alpha256, alpha256[::-1])
testFailed = testFailed or (not (result and result["alphabetLength"] == 256))
result = edlib.align(list(range(256)), list(range(255, -1, -1)))
testFailed = testFailed or (not (result and result["editDistance"] == 256))
try:
    edlib.align(list(range(257)), list(range(256, -1, -1)))
    testFailed = True
except ValueError:
    pass
try:
    edlib.align(''.join(chr(0x2000 + i) for i in range(257)), "a")
    testFailed = True
except ValueError:
    pass

if testFailed:
    print("Some of the tests failed!")
else:
    print("All tests passed!")

sys.exit(testFailed)
