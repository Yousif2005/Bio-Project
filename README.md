# BioKit — Integrated Bioinformatics Toolkit

Python 3.10+ bioinformatics algorithms package for Labs 1–7, with a shared REPL, CLI, deterministic six-stage pipeline, optional Tkinter GUI, and optional parallel search tools.

## Requirements

- Python 3.10 or newer
- Tkinter is required only for the optional GUI (on Windows, install Python with Tcl/Tk support)
- No third-party runtime dependencies

## Windows setup (PowerShell)

From the folder containing `pyproject.toml`:

```powershell
py --version
py -m venv .venv
.venv\Scripts\Activate.ps1
py -m pip install -e .
```

If PowerShell blocks activation, run this once in the current terminal and activate again:

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
```

## Run the interfaces

```powershell
# Interactive REPL
biotoolkit
# Or without installing the console script
py -m biotoolkit

# CLI examples
toolkit fasta --fasta data/example.fasta
toolkit translate --seq ATGCGTTAGC
toolkit digest --seq AAAAGAATTCTTTT --site GAATTC --cut-offset 1
toolkit pdp-brute --lengths 2 2 3 3 4 5 6 7 8 10
toolkit pdp-bb --lengths 2 2 3 3 4 5 6 7 8 10
toolkit motif-search --seqs ACGTACGT TTGTACGT --k 4
toolkit reversals --perm 3 1 4 2 5
toolkit pancake --perm 3 1 4 2 5

# Six-stage pipeline
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --cut-offset 1 --motif-len 4 --window 20 --out report.txt

# Optional GUI
py -m biotoolkit.biotoolkit_gui

# Optional parallel benchmark
py -m biotoolkit.bonus_parallel
```

## REPL examples

```text
biotoolkit> set seq = "ATGCGTTAGC"
biotoolkit> reverse_complement(seq)
biotoolkit> sites = find_sites(seq, "GAATTC")
biotoolkit> ls
biotoolkit> help reverse_complement
biotoolkit> quit
```

Expressions are evaluated through a restricted AST interpreter and function allowlist; arbitrary Python `eval` is not used.

## Tests

The assignment requires Python's built-in `unittest` (not pytest):

```powershell
py -m unittest discover -s tests -v
```

## Important team handoff item

Before submission, replace the clearly marked student/owner/reviewer fields in `contract.md` with the actual names of your 4–6 team members and assign every module a primary owner and secondary reviewer. Those names cannot be inferred from the code archive.
