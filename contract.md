# BioKit Contract

## Team (complete with the actual 4–6 team members)
- Member 1: **[ENTER FULL NAME]**
- Member 2: **[ENTER FULL NAME]**
- Member 3: **[ENTER FULL NAME]**
- Member 4: **[ENTER FULL NAME]**
- Member 5 (if applicable): **[ENTER FULL NAME]**
- Member 6 (if applicable): **[ENTER FULL NAME]**

## Public modules and responsibilities
- `lab1_dna.py`: DNA sequence utilities, restriction-site search, FASTA parsing, GC content, storage estimate.
- `lab2_ops.py`: transcription, translation, mutation classification, PCR calculations, restriction digest.
- `lab3_pdp_brute.py`: distance multisets, site-count inference, brute-force Partial Digest Problem, mirror maps.
- `lab4_pdp_bb.py`: distance calculations, branch-and-bound PDP, PLACE helper, simplified PDP.
- `lab5_motif_score.py`: profiles, consensus, score, information content, greedy and brute-force motif search.
- `lab6_motif_search.py`: Hamming distance, median string, nearest windows, branch-and-bound median search.
- `lab7_rearrangements.py`: reversal operations, greedy reversal sorting, exact BFS distances, pancake sorting.
- `pipeline.py`: sole deterministic six-stage report generator.
- `repl.py`: interactive command loop and restricted expression dispatcher.
- `cli.py`: argparse subcommand interface.
- `bonus_parallel.py`: optional multiprocessing implementations and benchmark.
- `biotoolkit_gui.py`: optional Tkinter visual interface using shared core functions.

## Ownership & reviews (REQUIRED: replace every placeholder with team member names)
| Module / component | Primary owner | Secondary reviewer |
|---|---|---|
| `lab1_dna.py` | [NAME] | [NAME] |
| `lab2_ops.py` | [NAME] | [NAME] |
| `lab3_pdp_brute.py` | [NAME] | [NAME] |
| `lab4_pdp_bb.py` | [NAME] | [NAME] |
| `lab5_motif_score.py` | [NAME] | [NAME] |
| `lab6_motif_search.py` | [NAME] | [NAME] |
| `lab7_rearrangements.py` | [NAME] | [NAME] |
| `pipeline.py` | [NAME] | [NAME] |
| `repl.py` | [NAME] | [NAME] |
| `cli.py` | [NAME] | [NAME] |
| `bonus_parallel.py` (bonus) | [NAME] | [NAME] |
| `biotoolkit_gui.py` (bonus) | [NAME] | [NAME] |

## Indexing contract
- Biological restriction-site positions returned by `find_sites` are 1-based start positions.
- `consensus_score` and `nearest_windows` use 1-based start positions.
- Reversal bounds passed to `reverse` are 1-based and inclusive.
- Python sequence/list indices and `most_gc_rich_window` start index are 0-based.
- Pipeline restriction-map coordinates use the cut coordinate `site_start - 1 + cut_offset`, with endpoints 0 and sequence length.

## Runtime & packaging
- Python 3.10+.
- Runtime implementation uses only the Python standard library.
- `setuptools` is a build backend only; it is not imported by runtime modules.
- `pyproject.toml` declares `dependencies = []` and console scripts `biotoolkit` and `toolkit`.

## Determinism
- Pipeline report uses a fixed six-section order and stable sorting.
- No timestamps, hostnames, locale-dependent values, or absolute paths are written into the report.
- Any randomized examples/benchmarks use seed 42.
- Identical pipeline inputs and options produce byte-identical report output.

## Edge-case behavior
- Empty DNA/FASTA inputs return empty or zero-valued results where meaningful.
- Lowercase bases are normalized to uppercase.
- GC content ignores ambiguous/non-ACGT symbols in its denominator; if no valid A/C/G/T symbols exist, it returns 0.0.
- Strict base operations such as complement and hydrogen-bond counting raise `ValueError` for invalid bases.
- Translation ignores incomplete trailing codons and stops at a stop codon; a sequence without AUG returns an empty protein.
- Empty PDP multisets return no nontrivial solutions; an enzyme with no cuts yields the trivial endpoint map in the pipeline.
- Motif searches return safe empty/zero results when motif length is non-positive or exceeds the shortest sequence.
- A length-one permutation has reversal distance zero and is handled without crashing.

## Interface contract
- REPL, CLI, GUI, and pipeline call the shared algorithm modules; interface modules do not reimplement algorithm logic.
- REPL supports `help`, `help <name>`, `ls`, `set <name> = <expr>`, and `quit`.
- REPL function calls resolve only through the explicit registry; arbitrary raw Python evaluation is not permitted.
- CLI and REPL pipeline paths call `pipeline.run_pipeline` and write the returned report text.
