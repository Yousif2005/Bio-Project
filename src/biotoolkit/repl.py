
import ast
import re
from pathlib import Path
import sys

from biotoolkit import (
    lab1_dna,
    lab2_ops,
    lab3_pdp_brute,
    lab4_pdp_bb,
    lab5_motif_score,
    lab6_motif_search,
    lab7_rearrangements,
    pipeline,
)


def _run_pipeline_cmd(
    fasta_path="data/example.fasta",
    enzyme="GAATTC",
    motif_len=4,
    window=20,
    out_path="report.txt",
    cut_offset=1,
    pdp_lengths=None,
    permutation=None,
):
    p = Path(fasta_path)
    text = p.read_text(encoding="utf-8")

    # Use the same input label logic as CLI
    label = str(p).replace("\\", "/")

    try:
        rel = p.resolve().relative_to(Path.cwd().resolve())
        label = str(rel).replace("\\", "/")
    except ValueError:
        label = p.name

    report = pipeline.run_pipeline(
        text,
        enzyme=enzyme,
        cut_offset=int(cut_offset),
        motif_len=int(motif_len),
        pdp_lengths=pdp_lengths,
        permutation=permutation,
        window=int(window),
        input_label=label,
    )

    Path(out_path).write_text(report, encoding="utf-8")
    return out_path


REGISTRY = {
    "complement": (lab1_dna.complement, "DNA complement (0-based)"),
    "reverse_complement": (lab1_dna.reverse_complement, "Reverse complement (0-based)"),
    "gc_content": (lab1_dna.gc_content, "GC content fraction"),
    "hydrogen_bonds": (lab1_dna.hydrogen_bonds, "Hydrogen bond count"),
    "is_palindromic_site": (lab1_dna.is_palindromic_site, "Check palindromic restriction site"),
    "find_sites": (lab1_dna.find_sites, "Find 1-based restriction site positions"),
    "most_gc_rich_window": (lab1_dna.most_gc_rich_window, "Most GC-rich window (0-based start)"),
    "parse_fasta": (lab1_dna.parse_fasta, "Parse FASTA text into dict"),
    "storage_mb": (lab1_dna.storage_mb, "Storage size in MB"),
    "transcribe": (lab2_ops.transcribe, "Transcribe DNA to mRNA"),
    "translate": (lab2_ops.translate, "Translate mRNA/DNA from start codon"),
    "classify": (lab2_ops.classify, "Classify point/frameshift mutation"),
    "pcr_copies": (lab2_ops.pcr_copies, "PCR copy count"),
    "cycles_needed": (lab2_ops.cycles_needed, "PCR cycles needed for target"),
    "digest": (lab2_ops.digest, "Restriction enzyme digest fragments"),
    "copy_sequential": (lab2_ops.copy_sequential, "Sequential string copying"),
    "copy_doubling": (lab2_ops.copy_doubling, "Doubling string copying"),
    "delta_multiset": (lab3_pdp_brute.delta_multiset, "Pairwise distance Counter"),
    "n_from_len": (lab3_pdp_brute.n_from_len, "Site count n from |L|"),
    "brute_force_pdp": (lab3_pdp_brute.brute_force_pdp, "Brute-force PDP solver"),
    "mirror": (lab3_pdp_brute.mirror, "Mirror reflection of site set"),
    "distances": (lab4_pdp_bb.distances, "Distances from point y to X"),
    "partial_digest": (lab4_pdp_bb.partial_digest, "Branch-and-bound PDP solver"),
    "place": (lab4_pdp_bb.place, "Recursive PLACE helper"),
    "spdp": (lab4_pdp_bb.spdp, "Simplified PDP solver"),
    "profile": (lab5_motif_score.profile, "Motif column profile"),
    "consensus": (lab5_motif_score.consensus, "Motif consensus string"),
    "score": (lab5_motif_score.score, "Motif score"),
    "info_content": (lab5_motif_score.info_content, "Column information content in bits"),
    "consensus_score": (lab5_motif_score.consensus_score, "Score for 1-based start vector"),
    "windows": (lab5_motif_score.windows, "Sliding length-l windows"),
    "greedy_motif_search": (lab5_motif_score.greedy_motif_search, "Greedy motif search"),
    "brute_force_motif": (lab5_motif_score.brute_force_motif, "Exhaustive motif search"),
    "hamming": (lab6_motif_search.hamming, "Hamming distance"),
    "total_distance": (lab6_motif_search.total_distance, "Total motif distance"),
    "brute_force_median": (lab6_motif_search.brute_force_median, "Exhaustive median string search"),
    "nearest_windows": (lab6_motif_search.nearest_windows, "1-based closest window positions"),
    "median_string_bb": (lab6_motif_search.median_string_bb, "Branch-and-bound median string"),
    "reverse": (lab7_rearrangements.reverse, "1-based reversal rho(i, j)"),
    "simple_reversal_sort": (lab7_rearrangements.simple_reversal_sort, "Greedy reversal sort"),
    "bfs_distances": (lab7_rearrangements.bfs_distances, "Exact BFS reversal distances"),
    "pancake_sort": (lab7_rearrangements.pancake_sort, "Pancake prefix reversal sort"),
    "pipeline": (_run_pipeline_cmd, "Run 6-stage pipeline and write report.txt"),
}


BUILTINS = {
    "help": "List commands or inspect <name>",
    "ls": "List session variables",
    "set": "Bind expression to session variable: set <name> = <expr>",
    "quit": "Exit REPL",
}


def _eval_expr(expr, session):
    tree = ast.parse(expr.strip(), mode="eval")

    def _eval_node(node):
        if isinstance(node, ast.Expression):
            return _eval_node(node.body)

        if isinstance(node, ast.Constant):
            return node.value

        if isinstance(node, ast.Name):
            if node.id in session:
                return session[node.id]
            raise NameError(f"Unknown variable '{node.id}'")

        if isinstance(node, ast.List):
            return [_eval_node(elt) for elt in node.elts]

        if isinstance(node, ast.Tuple):
            return tuple(_eval_node(elt) for elt in node.elts)

        if isinstance(node, ast.Set):
            return {_eval_node(elt) for elt in node.elts}

        if isinstance(node, ast.Dict):
            return {
                _eval_node(k): _eval_node(v)
                for k, v in zip(node.keys, node.values)
            }

        if isinstance(node, ast.UnaryOp):
            val = _eval_node(node.operand)

            if isinstance(node.op, ast.UAdd):
                return +val

            if isinstance(node.op, ast.USub):
                return -val

            raise ValueError("Unsupported unary operator")

        if isinstance(node, ast.BinOp):
            left = _eval_node(node.left)
            right = _eval_node(node.right)

            if isinstance(node.op, ast.Add):
                return left + right

            if isinstance(node.op, ast.Sub):
                return left - right

            if isinstance(node.op, ast.Mult):
                return left * right

            if isinstance(node.op, ast.FloorDiv):
                return left // right

            if isinstance(node.op, ast.Div):
                return left / right

            raise ValueError("Unsupported binary operator")

        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name):
                raise ValueError("Direct calls only")

            fname = node.func.id

            if fname not in REGISTRY:
                raise KeyError(fname)

            func = REGISTRY[fname][0]

            args = [_eval_node(a) for a in node.args]

            kwargs = {
                kw.arg: _eval_node(kw.value)
                for kw in node.keywords
                if kw.arg
            }

            return func(*args, **kwargs)

        raise ValueError("Unsupported expression")

    return _eval_node(tree)


def handle_line(line, session):
    text = line.strip()

    if not text:
        return True, None

    parts = text.split(maxsplit=1)
    head = parts[0]
    rest = parts[1].strip() if len(parts) > 1 else ""

    if head == "quit":
        return False, None

    if head == "ls":
        if not session:
            return True, "(empty)"

        return True, "\n".join(
            f"{k} = {repr(v)}"
            for k, v in session.items()
        )

    if head == "help":
        if rest:
            if rest in BUILTINS:
                return True, f"{rest}: {BUILTINS[rest]}"

            if rest in REGISTRY:
                fn, summary = REGISTRY[rest]
                doc = (fn.__doc__ or "").strip()
                return True, f"{rest}: {summary}\n{doc}".strip()

            return True, f"error: unknown command '{rest}'. try 'help'."

        lines = [
            f"{name}: {desc}"
            for name, desc in BUILTINS.items()
        ]

        lines.extend(
            f"{name}: {desc}"
            for name, (_, desc) in REGISTRY.items()
        )

        return True, "\n".join(lines)

    if head == "set":
        match = re.fullmatch(r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)", rest, flags=re.S)
        if not match:
            # Keep backward compatibility with the earlier `set name expr` form.
            legacy = rest.split(maxsplit=1)
            if len(legacy) != 2:
                return True, "error: usage 'set <name> = <expr>'."
            var_name, expr_str = legacy
        else:
            var_name, expr_str = match.group(1), match.group(2)

        try:
            session[var_name] = _eval_expr(expr_str, session)
            return True, repr(session[var_name])

        except Exception as exc:
            return True, f"error: {exc}"

    try:
        result = _eval_expr(text, session)

        return True, repr(result) if result is not None else None

    except KeyError:
        return True, f"error: unknown command '{head}'. try 'help'."

    except Exception as exc:
        return True, f"error: {exc}"


def main(argv=None):
    session = {}

    in_stream = sys.stdin
    out_stream = sys.stdout

    while True:
        if in_stream.isatty():
            out_stream.write("biotoolkit> ")
            out_stream.flush()

        line = in_stream.readline()

        if not line:
            break

        keep_going, output = handle_line(line, session)

        if output is not None:
            out_stream.write(str(output) + "\n")
            out_stream.flush()

        if not keep_going:
            break
