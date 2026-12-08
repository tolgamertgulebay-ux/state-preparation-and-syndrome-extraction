Programs and data for the paper

    State preparation and syndrome extraction for quantum error correction: exact CNOT counts for CSS states,
    measurements on superconducting processors, and schedules for bivariate bicycle codes

Part I of the paper (Sections 2 to 10). This archive holds the programs for the classifications and checks of
Section 6, for the searches of Sections 7, 9.1 and 9.2 and for the checks of Sections 8 and 10, the lists of classes
of rank at most five, summary files for rank six, the generator of the benchmark of Section 9.4 with the optimum of
each of its 308 558 codes, the circuits of Section 9.3 with a script that checks them, and for Section 9.5 the
search program, the optimum and a smallest helper set of every orbit, and a script that checks them.

Parts II to IV (Sections 11 to 17). The archive holds the preparation circuits for the codes of Sections 11.1 and
11.2 with a script that checks every one of them, the compiled circuits and the measured counts of the eight jobs of
Section 12 with a script that recomputes the tables of that section, and for Sections 13 to 16 all schedules, the
codes, the failure counts of every simulation, the exact circuit distances, a description of the noise and platform
models, the schedule with six gate steps of Section 14.4 with a script that checks it, and scripts that recompute
Tables 19 and 20, the windows of Section 16.3 and the bound of Section 16.5.

Numbers of sections, theorems, tables and equations are those of the paper.


1. Folders
----------

  supplement/     circuits of Section 9.3 (OpenQASM) and verify.py, which checks them and the example of Section 7.2
  rank5/          Section 6.1: classes of spanning sets of rank at most five (Proposition 19, Table 1)
  rank6/          Section 6.2 and 6.4: classification in rank six (Proposition 20, Tables 3 and 4), both implementations
  stuck_sets/     Sections 7 and 8: stuck sets of rank 7 and 8, the examples from the dunce hat, checks of Section 8,
                  and the satisfiability formulation mentioned at the end of Section 6.4
  exhaustive/     Section 9.1: all states on at most eleven qubits. Section 10: Hadamard and phase gates inside
                  the circuit
  helper_search/  Section 9.2: lower bounds for t_min of the codes of Table 5 and of the Golay code (Section 9.3)
  benchmark/      Section 9.4: generator of the 1 000 000 random codes, optimum of the 308 558 codes with
                  min(k, n-k) <= 6
  linear_maps/    Section 9.5: CNOT circuits for linear maps with free output order, n <= 6: optimum and
                  bound for every orbit, bfs_bases.cpp and check_linear.py
  large_codes/    Section 11: preparation circuits for the 28 codes of Section 11.2, for the product construction
                  of that section and for the five bivariate bicycle codes of Section 11.1, with check_circuits.py
  hardware/       Section 12: compiled circuits and measured counts of the eight jobs, the seven codes, analyse.py
  schedules/      Sections 13 to 16: schedules, codes, failure counts, circuit distances, models, and the programs
                  schedule_tables.py, resource_bound.py and check_six_steps.py


2. Requirements
---------------

  Python 3.11 (used: 3.11.9) with numpy (2.4), stim (1.16), igraph (the package python-igraph, 1.0) and python-sat
  (1.9, which provides the solvers CaDiCaL 1.9.5 and Glucose 4). supplement/verify.py and the Python programs of
  benchmark/ and helper_search/ need the standard library only.
  A C++17 compiler with the GCC builtins and unsigned __int128 (used: g++ 16.2). All programs are built with
      g++ -O3 -std=c++17 -march=native -o NAME.exe NAME.cpp
  and orbits5.cpp, bfs10.cpp and bfs11.cpp in addition with -pthread. The Python programs call the executables
  classify6.exe, independent6.exe (in rank6/), complete_search.exe and brute_force.exe (in helper_search/) under
  exactly these names, next to the sources, on every operating system.
  Every Python program is started inside its own folder: cd FOLDER, then python PROGRAM ARGUMENTS. A final argument
  W is the number of worker processes. The programs write their output files into their own folder, so a run replaces
  the stored result files of the same name.
  The programs of large_codes/, hardware/ and schedules/ and check_linear.py in linear_maps/ need the Python
  standard library only (run with Python 3.11 and 3.13) and are started inside their own folder as well.
  bfs_bases.cpp in linear_maps/ is built like the other C++ programs.


3. Words used in the programs
-----------------------------

  point set D     the distinct nonzero columns of a generator matrix of the code S, as vectors of F_2^r (Section 2.2).
                  A vector is an integer whose binary digits are its coordinates.
  mask            a set of points as one integer: bit v is set when the point v belongs to the set. Only the lists
                  rank5/classes_r<R>.jsonl use bit v - 1 for the point v.
  triangle        a line {x, y, x + y} of a point set. "def" is the deficiency, "t" or "t_r" the least number of
                  helpers t_min, "W" a witness (a set of helpers that brings the deficiency to zero).
  cap             a set of points without lines.
  family, T       the spanning sets with t_min >= T. For T = 1 this is the family Q of Section 6.2.
  relation bound  the bound of Theorem 1 with min(t_min, 2) in place of t_min (exhaustive/).
  moves A, T      the good moves of Section 4.3: A deletes a point that lies on a line, T replaces a point x by x + u.
  B(S)            a + d - 2r + t_min(D), the bound of Theorem 1 for one side: r = rank, a = number of nonzero columns,
                  d = number of distinct nonzero columns.


4. supplement/
--------------

  This folder is the supplement that the paper describes in Sections 7.2 and 9.3.
      python verify.py
  checks the three circuits golay_43cx_depth6_a.qasm (Table 6), golay_43cx_depth6_b.qasm and golay_45cx_depth5.qasm
  (Table 7) and the 25-point stuck set (9) with its lines (10) and its circuit (11). Standard library only, under a
  second.


5. rank5/  (Section 6.1)
------------------------

  classes_r1.jsonl ... classes_r5.jsonl   one line per class of spanning sets of rank r: "mask" and "D" (the
                  representative), "orbit" (number of sets in the class), "S_t" (t_min), "W" (a minimum witness),
                  "S_bound" (2(d - r) + t_min) and "circuit" (Hadamard wires "h", CNOT gates "cx" as [control,
                  target]) for the reduced state, whose wire i carries the i-th point of D at the end.
  classes_r5_recheck.jsonl   the circuit of the one class of rank 5 for which the first pass found none.
  orbits5.cpp     orbits of GL(5, 2) on the subsets of the 31 points, sizes 0 to 15, by the least image under all
                  9 999 360 group elements. Output "size mask stabilizer_order", stored as orbits5_classes.txt.
                      ./orbits5.exe 8 > orbits5_classes.txt          (8 threads, several minutes)
                  For every size it prints that the orbit lengths add up to the binomial coefficient.
  classify_small.py   the classes of rank at most 4, found by applying every matrix to every set, compared with the
                  lists.      python classify_small.py 1 2 3 4       (seconds, with 1, 2, 6 and 36 classes)
  verify_classes.py   the separate check described in Section 6.1: t_min from the definition, the circuit with
                  Stim, the number of gates, and the sum of the orbit lengths against the number of spanning sets.
                      python verify_classes.py 1 2 3 4               (seconds)
                      python verify_classes.py 5                     (under 3 minutes, 1 326 classes,
                                                                      2 146 500 544 sets, 1 326 circuits correct)
  The numbers of Table 1 are the numbers of lines of the lists, the sums of "orbit", and the counts of "S_t".

  Not included: the program that searched for the circuits stored in these lists. It is part of a larger synthesis
  program. The lists do not depend on it being correct, because verify_classes.py checks every entry and shares no
  code with it. The classes of rank 5 with t_min >= 1 and their circuits are produced a second time by the programs
  of rank6/ (next section, with R = 5).


6. rank6/  (Sections 6.2 and 6.4)
---------------------------------

  classify6.cpp       first implementation: deficiency, t_min, enlargements, stuck test, good moves, chains of good
                      moves (the modes are listed at the top of the file)
  independent6.cpp    second implementation of deficiency, t_min and the stuck test (table of lines, dense
                      elimination, enumeration of all helper sets without pruning)
  classes6.py         caps, classification, summary, stuck test, good moves (drives classify6.exe)
  independent6.py     second implementation over every class, and the comparison (Table 4, rows 1 and 2)
  moves_independent6.py   the recorded good move of every class, checked with independent6.exe (Table 4, row 4)
  circuits6.py        circuit of every class from its chain of good moves, checked with Stim (Table 4, row 5). It
                      imports ../stuck_sets/stuck_search.py for the Stim check.
  probes6.py          completeness probes (Table 4, row 3)

  Build:
      g++ -O3 -std=c++17 -march=native -o classify6.exe classify6.cpp
      g++ -O3 -std=c++17 -march=native -o independent6.exe independent6.cpp

  The commands of each block below are run in the order given: "classes" writes the level files, "summary" the list
  family_r<R>_T<T>.jsonl, and the later commands read these files. After a new "classes" run the stored list of the
  archive belongs to other class representatives until "summary" has been run again.

  Rank 5 by the method of rank 6 (last paragraph of Section 6.4, each command takes seconds):
      python classes6.py selftest 5
      python classes6.py caps 5 6                 38 classes of caps
      python classes6.py classes 5 1 6            308 classes with t_min >= 1
      python classes6.py summary 5 1 6            classes and sets with t_min = 1, 2, 3: 236 / 261 266 512,
                                                  60 / 22 257 101, 12 / 480 159 (Table 1)
      python classes6.py stuck 5 1 6              2 121 sets, none stuck
      python classes6.py moves 5 1 1 6
      python independent6.py run 5 1 6
      python independent6.py compare 5 1
      python moves_independent6.py 5 1 6
      python circuits6.py classes 5 1 0 1 6       308 circuits correct

  Rank 6, sets with t_min >= 3 (seconds, 4 541 classes: 4 268, 272 and 1 with t_min = 3, 4 and 5):
      python classes6.py caps 6 6                 538 classes of caps
      python classes6.py classes 6 3 6
      python classes6.py summary 6 3 6
      python classes6.py moves 6 3 3 6
      python independent6.py run 6 3 6
      python independent6.py compare 6 3
      python moves_independent6.py 6 3 6
      python circuits6.py classes 6 3 0 1 6

  Rank 6, the full family (Proposition 20, Tables 3 and 4). Times are those of the runs behind the paper, with 8
  worker processes unless stated otherwise:
      python classes6.py caps 6 8
      python classes6.py classes 6 1 8            2 543 476 classes                          3 061 s
      python classes6.py summary 6 1 8            Table 3: classes and sets by t_min           976 s
      python classes6.py stuck 6 1 8              2 464 197 classes, 49 336 262 sets,          469 s
                                                  none stuck: Proposition 20(b)
      python classes6.py moves 6 1 1 8            a good move for every class (Table 3)        379 s
      python independent6.py run 6 1 8            Table 4, rows 1 and 2                       2 001 s
      python independent6.py compare 6 1
      python moves_independent6.py 6 1 8          Table 4, row 4                               607 s
      python circuits6.py classes 6 1 0 1 6       Table 4, row 5: 2 543 476 circuits,        17 104 s (6 workers)
                                                  83 985 994 CNOT gates
      python probes6.py cert 6 1 8                canonical forms of all classes (needed by the probes)
      python probes6.py uniform 6 1 7 30 20000 1 8    Table 4, row 3 (ii): 480 000 random sets   415 s
      python probes6.py neighbours 6 1 200 1 8        Table 4, row 3 (iii): 4 735 classes       2 798 s
      python probes6.py sublist 6 1 3 8           the classes with t_min >= 3 of this list are the 4 541 classes
                                                  of the separate classification with T = 3     73 s
  The full run writes about 500 MB into this folder: the level files family_r6_T1_d<d>.txt (one mask per line,
  50 MB), the list of classes family_r6_T1.jsonl (170 MB), the good moves family_r6_T1_moves.jsonl (203 MB), the
  canonical forms family_r6_T1_cert.bin (41 MB) and the output of the second implementation (19 MB). These files
  are not part of the archive. The commands above regenerate them. The workers run in parallel, so the
  representative of a class in a regenerated list can differ from the one of the original run. The numbers of
  classes, the orbit totals and the canonical forms do not depend on this.

  Stored results. For rank 6: family_r6_T1_summary.json (Table 3), family_r6_T1_stuck.json,
  family_r6_T1_moves.json, family_r6_T1_independent.json, family_r6_T1_moves_independent.json,
  family_r6_T1_circuits.json, family_r6_T1_circuits_sample.jsonl (400 of the circuits), family_r6_T1_probe.json,
  and for the sets with t_min >= 3 the complete list family_r6_T3.jsonl with family_r6_T3_moves.jsonl,
  family_r6_T3_summary.json and family_r6_T3_moves.json. For rank 5: the same files with r5 in the name, the list
  family_r5_T1.jsonl and family_r5_zero_circuits*.json(l), circuits for random sets of deficiency zero.
  caps_r5.txt and caps_r6.txt list the classes of caps as "size rank mask".

  The second complete run of Table 4, row 3 (i), used a build of classify6.cpp in which the function key_of was
  replaced by a different invariant key. That variant was not kept as a source file. Its outcome is the entry with
  mode "equal" in family_r6_T1_probe.json: 2 543 476 classes in each run, 2 543 476 in common. The check can be
  repeated with any other key that is invariant under GL(6, 2): build the variant under another name and run
      CLASSIFY6_EXE=other.exe CLASSIFY6_SUFFIX=_b python classes6.py classes 6 1 8
      CLASSIFY6_SUFFIX=_b python probes6.py cert 6 1 8
      python probes6.py equal 6 1 - _b


7. stuck_sets/  (Sections 7 and 8, end of Section 6.4)
------------------------------------------------------

  stuck_search.py     randomised search for sets that satisfy the conditions of Proposition 21 (Section 7.2). Every
                      hit is checked again: witness on the dual side, circuit with one more gate than the bound,
                      Stim.       python stuck_search.py 7 40 3      (rank 7, 40 seconds, seed 3: sets with 25 points,
                                                                      bound 36, circuit 37)
                      stuck_search_r7.jsonl holds the twelve sets of rank 7 (25, 26 and 27 points),
                      stuck_search_r8.jsonl three sets of rank 8 (33 and 36 points, at 33 points bound 50, optimum 51).
  wide_search.py      the same kind of search for stuck sets in general, without the condition that the lines are
                      independent.    python wide_search.py 7 40 1 25 30     (rank, seconds, seed, least and
                      largest size). All stuck sets found so far have independent lines (end of Section 8).
  verify_examples.py  second check of the 17 examples (12 of rank 7, 3 of rank 8, 2 dunce hats) by other routines:
                      criterion, B(S), witness on the dual side, circuit.      python verify_examples.py
  dunce_hat.py, dunce_flag.py   triangulations of the dunce hat and the subdivision that removes triangles which are
                      not faces (Section 7.3). Used by dunce_exact.py and verify_examples.py.
  dunce_exact.py      the two examples of Section 7.3.     python dunce_exact.py 3 4
                      N = 3: n = 52, k = 16, bound 72, circuit with 73 gates. N = 4: n = 58, k = 18, 80 and 81.
                      Stored: dunce_exact_N3.json, dunce_exact_N4.json and the circuits (*_circuit.txt).
  theorem5_checks.py  Section 8: Lemma 24 and Lemma 25 on random sets of lines, Lemma 23 and Theorem 5 on the known
                      stuck sets. The proofs do not use it.      python theorem5_checks.py 2 1500      (seconds)
  smallest_stuck_sat.py   the configuration with 3r + 3 points that the proof of Theorem 5 excludes (case E = 1,
                      Pasch configuration), as a satisfiability problem. Unsatisfiable, as the proof says.
                          python smallest_stuck_sat.py 5 ; python smallest_stuck_sat.py 6       (seconds)
  stuck_sat.py        end of Section 6.4: sets of rank 6 with d points that satisfy the conditions of Proposition 21,
                      as a satisfiability problem (CaDiCaL).      python stuck_sat.py 6 D        for D = 22, ..., 40
                      Unsatisfiable for every D, results in stuck_sat_r6_d<D>.jsonl. Times of the stored runs:
                      3 136 s, 3 018 s, 1 190 s and 475 s for D = 22, 23, 24 and 25, a few seconds from D = 30 on.
  stuck_sat_cross.py  the same formulas with a second solver.     python stuck_sat_cross.py glucose4 6 40 39 38
                      stuck_sat_cross.jsonl: unsatisfiable for D = 22, ..., 40 (11 227 s and 7 585 s for D = 22
                      and 23).
  stuck_sat_extra.py  D = 22 and 23 once more with additional constraints that follow from counting.
                          python stuck_sat_extra.py 6 23        (1 to 3 minutes, stuck_sat_extra_r6_d<D>.jsonl)


8. exhaustive/  (Sections 9.1 and 10)
-------------------------------------

  bfs10.cpp, bfs11.cpp    breadth-first search over all k-dimensional subspaces of F_2^n, k <= n/2, one byte per
                      state. After the search the optimum of every state is compared with the relation bound.
                      bfs11 also decides the states above the relation bound: for each of them t_min >= 3 on one
                      side, so that the bound of Theorem 1 equals the optimum ("explained_by_3_helpers"). A state
                      for which this fails would be written to the file given as last argument.
      g++ -O3 -std=c++17 -march=native -pthread -o bfs11.exe bfs11.cpp
      ./bfs11.exe 6 1 3 6 unexplained.txt          arguments: n, least k, largest k, threads, file
      ./bfs11.exe 9 1 4 6 unexplained.txt          (7 s)
  One output line per k: "states" is the number of subspaces, "maxdist" the largest optimum, "exact" the number of
  states whose optimum equals the relation bound, "opt_above_bound" those above it, "unexplained" has to be 0.
  Stored: bfs11_n6_result.txt ... bfs11_n9_result.txt (2 109, 14 605, 308 992 and 4 141 728 subspaces with
  1 <= k <= n/2), bfs10_n10_result.txt (169 488 627, output of bfs10, about 6 minutes with 8 threads, 109 MB of
  memory, 44 982 states above the relation bound) and bfs11_n11_result.txt (4 466 744 371, about 3.5 hours, 3.6 GB
  of memory, 9 023 784 states above the relation bound, all explained). bfs11 can be run for n = 10 as well and then
  explains the 44 982 states.

  midcircuit_bfs.cpp  Section 10: search over all states that are reached with CNOT gates of cost 1 and Hadamard
                      gates (second argument 0) or Hadamard and phase gates (second argument 1) of cost 0 at any
                      place, compared with the model of the paper for every CSS state.
      g++ -O3 -std=c++17 -march=native -o midcircuit_bfs.exe midcircuit_bfs.cpp
      ./midcircuit_bfs.exe 6 0        (under a second)        ./midcircuit_bfs.exe 6 1        (about a minute)
  Stored: midcircuit_n2_6_h.txt, midcircuit_n7_h.txt (9 845 550 states, 29 212 CSS states) and
  midcircuit_n6_hs.txt (4 922 775 stabilizer states up to signs, 2 825 CSS states). In every case no CSS state needs
  fewer CNOT gates in the larger model.


9. helper_search/  (Section 9.2, Table 5)
-----------------------------------------

  helper_bound.py     the recursive search of Section 9.2 (cases (A) and (B)) and the enumeration of all helper sets
  complete_search.cpp second implementation of the recursive search
  brute_force.cpp     enumeration of all sets of at most TMAX points outside D
  run_search.py       runs one of the three on a side of a code. table5_sides.json holds the generator matrices of
                      the codes and the point sets of their sides (Hx: the code S of the logical zero state,
                      Hz+Lz its dual, Hx+Lx the code S of the logical plus state, Hz its dual).
  verify_search.py    the recursive search against the enumeration on random point sets of rank 3 to 6
  table5_bounds.json  the rows of Table 5 and the Golay code: side, r, a, d, the lower bound for t_min, the bound of
                      Theorem 1, the number of CNOT gates of a known circuit, and how the row was obtained

      g++ -O3 -std=c++17 -march=native -o complete_search.exe complete_search.cpp
      g++ -O3 -std=c++17 -march=native -o brute_force.exe brute_force.cpp
      python run_search.py list
      python run_search.py code12 Hx 3                 t_min = 2, bound 16 (rows of rank at most 6: exact t_min)
      python run_search.py colour17 Hx 4 --brute       132 591 942 sets, no witness: t_min >= 5, bound 23     (12 s)
      python run_search.py surface25 Hx 5              390 808 nodes, no witness: t_min >= 6, bound 28         (3 s)
      python run_search.py surface25 Hx 5 --python     the same number of nodes with helper_bound.py          (50 s)
      python run_search.py golay Hx 7                  2 683 578 nodes, no witness: t_min >= 8, bound 32      (15 s,
                                                       with --python about 5 minutes)
      python run_search.py colour19 Hx 6 --gain        96 074 768 nodes, no witness: t_min >= 7, bound 27  (11 minutes)
      python verify_search.py 1000 1                   933 instances, no mismatch                    (under 3 minutes)
  The node count of the [[19,1,5]] code belongs to the order of candidates selected by --gain. Without this option
  complete_search.exe uses the order of helper_bound.py and visits the same nodes as the Python program.
  "certified": true in the output means that case (B) was excluded at every node.


10. benchmark/  (Section 9.4)
-----------------------------

  generate.py         the 1 000 000 random codes (seed 20261204, five families). A code is [idx, family, k, m, rows]
                      with the generator matrix [I_k | A] of S, and rows[i] is row i of A as an integer.
                          python generate.py 1000000 benchmark.jsonl.gz       (about a minute, 61 MB)
  optimum.py          for every code with min(k, m) <= 6: t_min of the smaller side by the two programs of rank6/,
                      the bound B, a circuit with exactly B CNOT gates from a chain of good moves (Lemma 13), copies
                      (Lemma 10) and, for the dual side, Lemma 6. The circuit is verified by simulation.
                          python optimum.py --workers=6                       (about 90 s)
                          python optimum.py --count=30000 --workers=6         (first 30 000 codes, seconds)
                      It needs ../rank6/classify6.exe and ../rank6/independent6.exe, writes run.jsonl.gz,
                      run_circuits.jsonl.gz (the 308 558 optimal circuits) and run_summary.json, and compares its rows
                      with optimum.jsonl.gz.
  optimum.jsonl.gz    one row per code: [idx, family, k, m, r, side, a, d, t_min, optimum, best_reference], where
                      side is "S" or "Sperp" (the side of rank r = min(k, m)) and best_reference is the smallest
                      CNOT count of the five reference circuits of Section 9.4.
  optimum_summary.json    totals: 308 558 codes, 5 920 031 CNOT gates, t_min = 0 for 247 947 codes and >= 3 for
                      17 700, best reference above the optimum for 43 439 codes by 86 541 gates.

  Not included: the programs that produced the reference circuits (they call the library MQT QECC and
  implementations of the other constructions), so the column best_reference is data. The last sentence of Section
  9.4 (436 631 codes of the whole benchmark) also uses circuits for all 1 000 000 codes from a separate synthesis
  program and is not reproduced by this archive.


11. large_codes/  (Section 11)
------------------------------

  One file per circuit. The circuit acts on the all-zero state: Hadamard gates on the qubits "h", then the CNOT
  gates of "layers", layer by layer. A gate is [control, target]. "checks" holds the rows of the check matrix whose
  row space the circuit prepares (H_X for a logical zero state), each row as the list of its qubits. "cnot", "depth"
  and "fanout" are the numbers of the paper.

      surface_d<d>.json           rotated surface codes, d = 9, 13, 33, 45, 63, 99
      hex_colour_d<d>.json        hexagonal colour codes, d = 11, 13, 37, 51, 73, 115
      sqoct_colour_d<d>.json      square-octagon colour codes, d = 13, 45, 63, 89, 141
      bb_l<l>_m<m>.json           bivariate bicycle codes with A = x^3 + y + y^2 and B = y^3 + x + x^2 on the l x m
                                  torus, (l, m) = (6, 6), (9, 6), (12, 6), (24, 24), (36, 36), (48, 48), (72, 72)
      hgp_n<n1>_general.json      hypergraph products of a (3,4)-regular classical code of length n1 = 24, 36, 52,
                                  80 with itself, general construction
      hgp_n<n1>_product.json      the same four codes, the construction of Section 11.2 that uses the product
                                  structure (the numbers of Table 9)
      bb<n>_zero.json, bb<n>_plus.json    the codes [[72,12,6]], [[90,8,10]], [[108,8,10]], [[144,12,12]] and
                                  [[288,12,18]] of Section 11.1, both logical basis states

  The first five lines are the 28 codes of Section 11.2. The qubits are numbered as in the check matrices of the
  library MQT QECC 2.1.0, for which the circuits were synthesised. For the surface and colour codes the matrices are
  stored as that library produces them. For the bivariate bicycle codes and the hypergraph products
  check_circuits.py rebuilds them from "definition" (the polynomials, or the classical check matrix "h1").

  In a file bb<n>_plus.json "checks" is H_Z, and the stored circuit prepares the uniform superposition of the row
  space of H_Z. With a Hadamard gate on every qubit before and after it (the qubits outside "h" then start in the
  plus state, and every CNOT gate is reversed) it prepares the logical plus state, with the same number of gates and
  the same depth.

  "depth" is the number of layers. The layers come from the order in which the synthesis emits the gates: every gate
  is moved to the earliest layer that keeps it behind all earlier gates with which it does not commute.
  check_circuits.py tests the layered circuit itself and does not rely on this rule.

      python check_circuits.py                 42 files, 42 correct                              (about a second)
      python check_circuits.py surface_d99     one file

  For every file it tests that no qubit occurs twice in a layer, that the numbers of gates and layers are the
  stored ones, that every row of H, carried backwards through the circuit, is supported on the Hadamard qubits, that
  rank H equals the number of Hadamard gates, that the fan-out count is the stored one, and that H is the matrix of
  the definition where there is one. The header of the program explains why this shows that the circuit prepares
  the state. Columns of the output: n, rows of H, rank, Hadamard gates, CNOT gates, depth, fan-out count, whether
  H was rebuilt from the definition, and the row weights of H as weight:number.

  Not included: the synthesis programs, and the circuits that the reference tool produced for the codes with about
  1 000 qubits (right half of Table 9), which were not kept. Those numbers are the ones the tool reported.


12. hardware/  (Section 12)
---------------------------

  codes.json      the seven codes: "hx" and "hz" (rows of the check matrices) and "lz" (logical Z operators), as
                  lists of qubits
  job<k>_<device>_<hhmm>.json    one file per job (Table 11 and Section 12.3): "device", "submitted", "purpose",
                  "basis", "shots_per_circuit", "qpu_seconds" and "runs". A run has "code", "arm",
                  "two_qubit_gates", "depth", "predicted_error" (the prediction of the model used for the
                  selection), the compiled "circuit" as a list of [gate, qubits, parameter] on the physical qubits
                  of the device, and the "counts" of the measured bit strings. In a count key the outcome of data
                  qubit q is the q-th character from the right.
                  Arms: mqt_standard (A in Table 10: reference circuit, standard compilation), mqt_selected
                  (B: reference circuit placed by our selection), ours_final (C: our circuit), ours_safe (job 6:
                  the second circuit of the last paragraph of Section 12.3). In job 8 the suffix @d0 marks a
                  circuit selected with the uncorrected model and @d2 one selected with the corrected model.
  analyse.py      from the counts to the numbers of Section 12: accepted shots, decoded logical errors with their
                  intervals, the ratios of Tables 10 and 11.
                      python analyse.py                                                          (seconds)

  Not included: the programs that synthesised, selected and submitted the circuits. The files hold everything that
  was measured. Identifiers of the jobs at the provider are left out.


13. schedules/  (Sections 13 to 16)
-----------------------------------

  schedules.jsonl     one schedule per line: "name", "source", the period "P", "merged" (measurement and reset are
                      one operation), and for the X checks ("x") and the Z checks ("z") the steps of "reset" and
                      "measure" and the gates "cx" as [side, k, step]. For an X check, side "L" with k is the term
                      A_(k+1) on the left block and "R" the term B_(k+1) on the right block. For a Z check, "L" is
                      B_(k+1) transposed on the left block and "R" is A_(k+1) transposed on the right block. Steps
                      count from the start of a round and are taken modulo P in Table 13.
  codes.json          the codes: "l", "m" and the exponent pairs of the monomials of A and B
  results.json        memory experiments: per "code", "noise", "p", "rounds", "decoder" and "run", the "counts" of
                      every schedule as [failures in the X basis, failures in the Z basis, total number of shots]
  extra.json          the experiment with a transversal CNOT gate, the platform models (with the duration of a round
                      per schedule) and the leakage model
  distances.json      exact circuit distances: per code and schedule, keyed by the number of noisy rounds (Table 14)
  MODELS.txt          the noise models and platform models with all parameters
  schedule_tables.py  round durations of Section 16.1, Table 19, the windows of Section 16.3 and Table 20
                          python schedule_tables.py                                              (seconds)
  resource_bound.py   the bound of Section 16.5 from the numbers stated in the two resource estimates
                          python resource_bound.py                                               (seconds)
  six_steps_108_12_6.json  the schedule with six gate steps for the [[108,12,6]] code (Section 14.4). It is not
                      uniform: "x" and "z" list, for every X check and every Z check, its six gates as
                      [data qubit, step]. The numbering of the checks and qubits is stated in check_six_steps.py.
  check_six_steps.py  tests this schedule: its gates are the pairs (check, qubit) of the check matrices, no qubit
                      has two gates in one step, and every measurement measures its check
                          python check_six_steps.py                                              (seconds)

  Not included: the programs that build the circuits from the schedules, run the simulations, enumerate the uniform
  schedules of Section 14.2, decide the satisfiability problems of Section 14.4 and compute the circuit distances.
  The simulations use Stim and the decoders of the package ldpc with the settings of Section 13.4. The circuits are
  determined by schedules.jsonl, codes.json and MODELS.txt.


14. linear_maps/  (Section 9.5)
-------------------------------

  A basis X of F_2^n is written as n integers. Bit i of an integer is coordinate i, so the unit vectors E are
  1, 2, 4, ...  A circuit of CNOT gates computes X if its final wire values are the elements of X in some order.

  bfs_bases.cpp     breadth-first search from E over the bases of F_2^n as sets, modulo permutations of the
                    coordinates. A move replaces one element x by x + y for another element y (one CNOT gate).
                    Prints one line per orbit: the smallest image of the basis, the optimum, the orbit size.
                        g++ -O3 -std=c++17 -march=native -o bfs_bases.exe bfs_bases.cpp
                        bfs_bases 6 > bfs6.txt                                            (under a minute)
  linear_n<n>.txt   n = 2 .. 6, one line per orbit: v_1 .. v_n, the optimum, the orbit size, t_min(E u X) and one
                    helper set of that size. The first n + 2 numbers are the output of bfs_bases, and t_min is from
                    the complete enumeration of helper_search/brute_force.cpp. The bound of Proposition 27 is
                    the number of v_i that are not unit vectors plus t_min.
  check_linear.py   python check_linear.py                   the files and the numbers of Section 9.5  (seconds)
                    python check_linear.py --bfs             the optima for n <= 5 by a search in Python
                    python check_linear.py --bfs-file bfs6.txt    linear_n6.txt against a fresh run of bfs_bases
                    python check_linear.py --tmin            every t_min again: with helper_search/brute_force.exe
                                                             if it has been built (seconds), otherwise in Python
                                                             (n = 6: about two minutes with --jobs 6)
                    python check_linear.py --ordered         the count for a prescribed output order, n = 4

  Without options the script tests that every listed set is a basis, that the orbit sizes add up to the number
  of bases, that every helper set gives deficiency zero, that the bound does not exceed the optimum, and the
  numbers and the two examples of Section 9.5.
