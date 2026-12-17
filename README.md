# Minimum diameters of Hilbert cubes under prime residue restrictions

**Scott Hicks**

Computation and data for [hexagon:2612.02965v1](https://hexagonmath.org/2612.02965v1), December 16, 2026

A proper cube has a different integer sum for every subset of its axes. A prime test passes if at least one residue is absent. The least diameter among proper cubes passing every prime test is OEIS A398220. A finite cutoff means that only primes up to that cutoff are used. Each saved axis list is in original units.

**Main claim.** The two searches exclude every proper admissible eight-dimensional cube of diameter at most 32,000. A separate search of small starting primes extends this to translated cubes of actual primes. Neither the exact eighth term nor the existence of prime translates of the upper example is established.

Scott Hicks initiated the investigation and asked for a different method of checking the eight-dimensional bound. OpenAI's Codex (GPT-6) generated the mathematical arguments, software, computations and manuscript. No independent human verification, peer review or priority claim is implied.

The linked preprint gives the main bound on page 2, the insertion procedure on page 4 and the full prime-incidence table on page 6. All code, data and search logs needed for the computations are here. The two implementations use different algorithms and were developed as part of the same investigation.

## Download and reproduce

**[Download the complete 353-file research archive](https://github.com/scottandkellisue-hub/hilbert-cubes/raw/refs/heads/main/Hilbert_Cubes_Code_and_Data.zip)** (302 KiB). This is the input for reproducing the paper. It contains the full source tree, input data, output lists, raw logs, tests, and replay instructions. Its SHA-256 digest is `e8b0a6ae1b84a5c2511fd63da5dfdc7a516cf6e5c0d680b47141142ba9de9cee`.

For a quick inspection on GitHub, the files below are exact copies from the archive. The scripts expect the original folder layout. **Extract [Hilbert_Cubes_Code_and_Data.zip](./Hilbert_Cubes_Code_and_Data.zip) before running any checks**, even if you cloned this repository.

| Question | Files to inspect |
| --- | --- |
| How were the eight axes searched? | [Increasing axes](./cube_bound.cpp) and [seven multiples of six plus one insertion](./core31.cpp) |
| What happened at the last three primes? | [1,081 candidate lists](./survivors.csv), [joint counts](./incidence.txt), [last witness](./last_witness.csv) |
| What are the minima at each cutoff? | [Dimension eight](./minima.csv) and [dimensions one through seven](./dimensions_1_to_7.csv) |
| Where are the run counts? | [Initial search transcript](./search.txt), [run totals](./runs.csv), [37 parts](./shards.csv) and [17 parts at cutoff 29](./shards_29.csv) |
| How are the results checked? | [Saved outputs](./verify.py), [prime incidence](./check_incidence.py), [smaller dimensions](./small_dimensions.py) and [replay script](./replay.sh) |

With Python 3.10 or later, open a terminal in the directory containing the research archive. The first two commands extract it and enter its working directory. Use that directory for all remaining commands and relative paths in this README. The outer checksum file covers the download and preview copies. The one inside the archive covers the original research tree.

~~~bash
python3 -m zipfile -e Hilbert_Cubes_Code_and_Data.zip .
cd hilbert-cubes
python3 verify.py
python3 check_incidence.py
~~~

The verify.py program checks saved results. The check_incidence.py program tests all 1,081 saved lists in two different ways. Its output should show 33 lists surviving the test at 37 and all 33 failing at 43. Either program stops with an error on a discrepancy. Leave Python assertions enabled. Neither command repeats the exhaustive searches. To recompute a sample, use the Linux setup in the full reproduction section and run `bash replay.sh sample`.

The two full search entry points are `original/cube_bound.cpp` (axes in increasing order) and `source/core31.cpp` (seven multiples of six and a final insertion). The first run recorded its final counts in `original/search.txt`. The second saved 37 disjoint parts in `logs/v32/`. A zero-byte `.axes` file records a completed part with no solutions. Its associated counters and log are necessary. Preserve these files when unpacking the archive.

## What was checked for this edition

The original records include the two exhaustive runs through diameter 32,000. The source code and records for those runs are unchanged. Each SHA256SUMS file excludes itself. The December 16 release checks included the saved-result validators and the sample, joint and checks modes of the replay script. The entire long search was not repeated for the editorial revision.

The additional check in check_incidence.py recomputes every represented residue from every one of the 1,081 saved axis lists. One path uses cyclic shifts on the 37 raw output files. The other uses ordinary subsets from the CSV. The two lists of results agree for every axis set. All 33 sets passing 37 fail at 43. This does not by itself establish that all possible sets were saved. The enumeration in Section 2 addresses completeness. Refer to logs/incidence.txt for the counts in Table 3.

## Quick checks

Use Python 3.10 or later, with assertions enabled. The scripts need only the standard library. From the extracted directory, run

~~~bash
python3 verify.py
python3 check_incidence.py
python3 small_dimensions.py
python3 tests/verify_ordered.py
python3 source/base_case.py
python3 source/blocks.py
python3 source/mixed.py
~~~

On Linux, the archive contents can be checked with the following command.

~~~bash
sha256sum -c SHA256SUMS
~~~

The script verify.py recomputes the pair and triple counts, checks which part each candidate belongs to, tests the saved candidates by explicit subsets, checks agreement where two searches overlap, compares the finite proof logs and reconstructs the data tables in memory. The script small_dimensions.py checks minimum diameters and multiplicities in dimensions one through seven. The script tests/verify_ordered.py compares complete lists produced in different orders. The last three independently check the five-prime base case, the construction for large cutoffs and the joint examples at 7 and 13.

These are checks of recorded results. A list of surviving candidates cannot certify that no candidate was missed. An exhaustive replay is the appropriate test of that part of the argument.

## Full reproduction

The reference platform used GNU C++ 14.2.0 with OpenMP on Linux x86-64 and Python 3.12.16. The long runs were compiled using C++17, -O3, -march=native and -fopenmp. The portable replay script omits -march=native. GNU C++ is required for the first implementation, which includes bits/stdc++.h. Standard Unix shell utilities and Bash are also needed. No network access or downloaded data are needed to rerun the mathematics.

Select the number of CPU threads available. More threads may increase contention. The following example runs every stage. Allow substantial time for a complete replay. The stored elapsed times depend on the host, thread count and concurrent load.

~~~bash
export OMP_NUM_THREADS=8
bash replay.sh all
~~~

To isolate an individual stage use one of the following commands.

| Command | Work repeated |
| --- | --- |
| bash replay.sh sample | Recompute part 27 with the general solver, compare its solution list and counters, locate the last witness, and repeat the trial-division graph check |
| bash replay.sh checks | Both finite modulo-385 checks, the base case, local construction, single-prime proportions, table checks, small reference lists, root counts of the original search, prime starts, fixed-axis runs and the seven-dimensional benchmark |
| bash replay.sh joint | The joint construction at 7 and 13, both enumerations of the concentration bound at 7, 11 and 13 and the limiting examples |
| bash replay.sh cuts | Smaller dimensions and all eight-dimensional cutoffs through 29 |
| bash replay.sh main | The 37 parts of the seven-axis search in dimension eight through diameter 32,000, with tests through 31 |
| bash replay.sh ordered | Sorted-axis cross-checks at cutoffs 19, 23 and 29 |
| bash replay.sh original | Checked controls and the original exhaustive sorted-axis search through diameter 32,000 |

The replay script writes to a temporary directory. The test harness original/wheel_checks.cpp renames the included entry point. Some compilers warn that the renamed function has no explicit return. That function is never called by this harness. It compares deterministic counts or solution lists, leaving the recorded results unchanged. Timing and the order of progress messages vary. The first exhaustive run at 32,000 took 2,812 seconds. The completed parts of the second run took 3,588 seconds in total. These are elapsed times from a shared host, excluding interrupted parts. Other stages, in particular the sorted checks, add substantial time. For a compiler with a versioned executable name, set the environment variable CXX to that executable.

The sample mode is a shorter computational test of the decisive example. Part 27 includes the list of diameter 30,572 that survives the prime 41. From 9,079 initial pairs it gives 30 locally valid insertions, one collision and 29 proper solutions. The general implementation checks intermediate transitions explicitly. The optimized fixed-cutoff implementation is used by the main mode.

For a single part of the main calculation using the fixed implementation, run

~~~bash
g++ -O3 -std=c++17 -fopenmp source/core31.cpp -o core31
OMP_NUM_THREADS=4 ./core31 8 32000 31 test_case 27 37
cmp test_case.axes logs/v32/s27.axes
cmp test_case.counts logs/v32/s27.counts
~~~

The two optional arguments give the zero-based part and the number of parts. The program assigns feasible starting pairs in lexicographic order, beginning at index zero. Part j of n receives exactly the pairs at indices congruent to j modulo n. The main search consists of parts 0 through 36. The calculation at cutoff 29 and diameter 22,096 consists of parts 0 through 16. The sorted comparison at that cutoff uses a different ordered pair list in 31 parts.

Some runs were restarted after interruption. The archive includes completed outputs only. The 37 main parts and the 17 smaller-cutoff parts each have their own counters. No partial part is counted.

## Data

| File | Meaning |
| --- | --- |
| data/minima.csv | Exact minimum diameter and all minimizing axis lists for each tested cutoff in dimension eight that has a survivor. Count refers to unordered sets of axes. |
| data/dimensions_1_to_7.csv | All minima and minimizing axis lists at each relevant prime cutoff through dimension seven. A run name identifies the saved list used for retesting, or formula indicates direct use of a theorem. |
| data/survivors.csv | Every proper eight-axis list up to diameter 32,000 passing primes through 31, with the first prime that its sums cover. |
| data/last_witness.csv | One subset per residue at the last covering prime. Read the axes of the last row in minima.csv from left to right as bits 0 through 7, with bit 0 the least significant. The multiplicity counts all subsets in that residue. |
| data/runs.csv | Main stage totals and the earlier cutoff totals. Each limit is an inclusive bound on the original diameter. |
| data/shards.csv | Counters in each of the 37 parts at cutoff 31. |
| data/shards_29.csv | Counters for the 17 parts at cutoff 29. |

CSV tables use decimal integers and comma delimiters. The six files for dimension eight can be regenerated using python3 verify.py --write-data, and the other file using python3 small_dimensions.py --write-data. Run these options in a working copy if you want the original checksums to remain an independent reference.

### Meaning of counters

In a core run, n2 through n7 count increasing prefixes of the normalized entries b after the budget and residue checks. These prefixes may have repeated integer sums. Proper counts completed cores after testing distinctness. Insertions counts values of e tried after forcing the divisibility conditions for singleton omissions and applying the canonical rule when 3 divides e. Locally_valid counts candidates passing all remaining residue tests. Solutions also requires disjointness of the old and shifted sums.

The .counts files give separate rows for the first normalized entry modulo 32 and one total row. The .axes files list increasing positive original axes, one solution per line, or are empty for a completed part with no survivors. Completion and progress messages are in .log files.

In the sorted-axis solver a line at depth j has accepted/tried counts. Generation of the first two axes is separate. Some rejected extensions never reach the attempt counter because of filtering. Only the final accepted count includes the distinct-sums test and, for the original solver, all remaining prime tests. The two algorithms count different intermediate objects.

## Code and audit map

- original/ contains the exact first solver, the version with explicit checks, the early-count and mask-table programs, controls and original log. The upper example run is restricted to one path. The run in search.txt is exhaustive. The checked variant was run through 16,000 and on controls. The full second computation has separate source.
- source/core.cpp is the variable-cutoff version. The fixed versions core29.cpp and core31.cpp retain the generic header comment but accept only their respective cutoffs. The latter two differ only in the constant prime count. The code forms the seven entries with signed modular states and retests integer sums at insertion.
- source/mod385.cpp and source/cross385.py use two representations of the finite problem in the five-prime proof. The C++ code lifts absolute residues and tests translations. The Python program pairs projections modulo 35 and 11, encodes cyclic polynomial coefficients in 19-bit fields, and intersects sets of possible translations. There are at most 17 active entries. Coefficients are at most 2 to the 17th power, so the flag arithmetic cannot carry between fields.
- source/base_case.py independently enumerates the small base case of the five-prime proof. The program source/blocks.py verifies the modular construction for all 564 primes up to 4096 and the explicit examples at 29 and 31.
- source/peaks.py and tests/signed_peaks.cpp compute the maximum proportions in the single-prime result. One uses ordinary subset counts in ascending order. The other uses reflection symmetry of signed sums in descending order. The two output files give identical totals, optima and numbers of optimal sign-normalized multisets.
- source/mixed.py checks the explicit 7 and 13 construction and its scaled versions. For cutoffs 13 and 17, it constructs the entire initial block, enumerates all its subset sums and tests injectivity modulo the period. It also checks the largest multiplicity modulo the corresponding primorial.
- source/joint.cpp matches pairs along the coordinate modulo 13, with possible repetitions among the assembled lists. The alternative source/projections.py uses cyclic polynomial arithmetic, and tests/join_projections.cpp combines three projections using the coordinate modulo 7. The latter program takes its text input from the Python script. These procedures differ in count conventions. Each exhausts all possible counterexamples. The replay script regenerates the intermediate pair file in a temporary directory.
- source/prime_starts.py uses an ordinary prime sieve and searches the integer vertices. The output for dimension eight is in logs/prime_starts.txt. Runs for dimensions two through seven are in logs/lower/base*.txt. The C++ test in tests/starts_graph.cpp uses trial division, compatibility of pairs of steps and sorted prime vertices to check the dimension-eight counts for every starting prime through depth six. The independent graph counts are in logs/starts_graph.txt.
- source/overlap.cpp adapts the checked sorted solver by fixing each four-element subset of the upper example, then resetting the first free lower bound. The first four entries of each output row are fixed axes. Only the remaining entries must increase. Sorting all eight entries recovers the identical upper example in every row.
- source/ordered.cpp and source/ordered29.cpp check smaller cutoffs in the globally increasing order. The compile-time LENGTH is the number of odd primes, including 3. The latter driver partitions before shuffling.
- tests/oracle.py directly builds small lists of even axes with ordinary sums. Tests include both a unique exception to divisibility by 3 and examples where there is no exception. The program tests/tables.cpp audits every nonempty folded state for primes through 19, samples the three larger signed transitions and tests recovery of the reported upper example. The recorded test also ran with GCC undefined-behavior checks.
- logs/lower/, logs/profile/, logs/q29/ and logs/v32/ contain the core calculations. The sorted results are under logs/ordered/ and logs/ordered29/. The two modulo-385 transcripts and other audit logs are immediately inside logs/.

## Scope and attribution

The interpretation of this project is limited to the stated bounds and finite sieve problems. The known upper example and the original definition of A398220 are due to Jacek Szymkowiak. A literature search cannot certify priority. The manuscript describes the author’s contribution and the role of OpenAI’s Codex. The author reviewed the manuscript. Further verification is pending.
