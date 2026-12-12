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

# Batch entry points must match single calls result for result.
batch_queries = ["ACGTACGT", "TTTT", "", "telephone", "ACTG", "GGGGCCCC", "ты милая"]
batch_targets = ["ACGTTCGT", "TTTTTT", "ACGT", "elephant", "CACTRT", "CCCCGGGG", "ты гений"]
for mode in ["NW", "SHW", "HW"]:
    for task in ["distance", "locations", "path"]:
        for k in [-1, 3]:
            batched = edlib.align_batch(batch_queries, batch_targets, mode=mode, task=task, k=k)
            arrays = edlib.align_batch_arrays(batch_queries, batch_targets, mode=mode, task=task, k=k)
            if not (batched and len(batched) == len(batch_queries)):
                testFailed = True
                continue
            for idx in range(len(batch_queries)):
                single = edlib.align(batch_queries[idx], batch_targets[idx], mode=mode, task=task, k=k)
                if single != batched[idx]:
                    testFailed = True
                for key in ["editDistance", "alphabetLength", "locations", "cigar"]:
                    if arrays[key][idx] != batched[idx][key]:
                        testFailed = True

# Shared query variant.
many_query = "ACGTACGTAC"
many_targets = ["ACGT", "TTTTTT", "GGGGCCCC", "", "elephant"]
for mode in ["NW", "SHW", "HW"]:
    for task in ["distance", "locations", "path"]:
        many = edlib.align_many(many_query, many_targets, mode=mode, task=task)
        many_arrays = edlib.align_many_arrays(many_query, many_targets, mode=mode, task=task)
        for idx in range(len(many_targets)):
            single = edlib.align(many_query, many_targets[idx], mode=mode, task=task)
            if single != many[idx]:
                testFailed = True
            if many_arrays["editDistance"][idx] != single["editDistance"]:
                testFailed = True
            if many_arrays["locations"][idx] != single["locations"]:
                testFailed = True
            if many_arrays["cigar"][idx] != single["cigar"]:
                testFailed = True

# Returned pathways stay valid after later batch calls.
kept_batch = edlib.align_batch(["telephone", "ACTG"], ["elephant", "CACTRT"], task="path")
kept_arrays = edlib.align_many_arrays("telephone", ["elephant"] * 1000, task="path")
snapshots = [r["cigar"] for r in kept_batch]
snapshot_arrays = kept_arrays["cigar"][0]
del kept_batch, kept_arrays
for _ in range(5):
    edlib.align_batch(batch_queries, batch_targets, task="path")
    edlib.align_many_arrays(many_query, many_targets * 100, task="path")
kept_again = edlib.align_batch(["telephone", "ACTG"], ["elephant", "CACTRT"], task="path")
if [r["cigar"] for r in kept_again] != snapshots:
    testFailed = True
if edlib.align("telephone", "elephant", task="path")["cigar"] != snapshot_arrays:
    testFailed = True

if testFailed:
    print("Some of the tests failed!")
else:
    print("All tests passed!")

sys.exit(testFailed)
