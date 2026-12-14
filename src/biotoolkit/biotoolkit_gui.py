import random
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from biotoolkit import (
    bonus_parallel,
    lab1_dna,
    lab2_ops,
    lab5_motif_score,
    lab6_motif_search,
    lab7_rearrangements,
)

SEED = 42


class BioToolkitGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("BioKit GUI")
        self.root.geometry("1120x740")
        self.rng = random.Random(SEED)

        self.dna_var = tk.StringVar(
            value="ATGCGTACGTTAGCTAGCATCGATCGTTAGCTAGCATCGATCGATGCGTACGTTAGCTA"
        )
        self.enzyme_var = tk.StringVar(value="GAATTC")
        self.cut_offset_var = tk.StringVar(value="1")
        self.window_var = tk.StringVar(value="12")
        self.motif_len_var = tk.StringVar(value="4")
        self.seqs_var = tk.StringVar(
            value="ATGCGTACGT, TTGCGTACGT, AGGCGTACGT, ATGCGTAGGT"
        )
        self.perm_var = tk.StringVar(value="3 1 4 2 5")
        self.rev_mode_var = tk.StringVar(value="reversals")
        self.jobs_var = tk.StringVar(value="1")
        self.status_var = tk.StringVar(value=f"Ready | Seed={SEED}")

        self._build_layout()
        self.draw_all()

    def _build_layout(self):
        top_controls = ttk.LabelFrame(self.root, text="Parameters", padding=8)
        top_controls.pack(fill=tk.X, padx=10, pady=(10, 6))

        ttk.Label(top_controls, text="DNA:").grid(row=0, column=0, sticky=tk.W, padx=(0, 4))
        ttk.Entry(top_controls, textvariable=self.dna_var, width=54).grid(
            row=0, column=1, columnspan=3, sticky=tk.EW, padx=(0, 8)
        )
        ttk.Button(top_controls, text="Load FASTA", command=self.load_fasta).grid(
            row=0, column=4, padx=2
        )
        ttk.Button(top_controls, text="Random DNA", command=self.generate_random_dna).grid(
            row=0, column=5, padx=2
        )

        ttk.Label(top_controls, text="Enzyme:").grid(
            row=1, column=0, sticky=tk.W, padx=(0, 4), pady=(6, 0)
        )
        ttk.Entry(top_controls, textvariable=self.enzyme_var, width=12).grid(
            row=1, column=1, sticky=tk.W, pady=(6, 0)
        )
        ttk.Label(top_controls, text="Offset:").grid(
            row=1, column=2, sticky=tk.E, padx=(4, 4), pady=(6, 0)
        )
        ttk.Entry(top_controls, textvariable=self.cut_offset_var, width=6).grid(
            row=1, column=3, sticky=tk.W, pady=(6, 0)
        )
        ttk.Label(top_controls, text="GC Window:").grid(
            row=1, column=4, sticky=tk.E, padx=(4, 4), pady=(6, 0)
        )
        ttk.Entry(top_controls, textvariable=self.window_var, width=8).grid(
            row=1, column=5, sticky=tk.W, pady=(6, 0)
        )

        ttk.Label(top_controls, text="Motif Seqs:").grid(
            row=2, column=0, sticky=tk.W, padx=(0, 4), pady=(6, 0)
        )
        ttk.Entry(top_controls, textvariable=self.seqs_var, width=54).grid(
            row=2, column=1, columnspan=3, sticky=tk.EW, padx=(0, 8), pady=(6, 0)
        )
        ttk.Label(top_controls, text="Motif Len:").grid(
            row=2, column=4, sticky=tk.E, padx=(4, 4), pady=(6, 0)
        )
        ttk.Entry(top_controls, textvariable=self.motif_len_var, width=8).grid(
            row=2, column=5, sticky=tk.W, pady=(6, 0)
        )

        ttk.Label(top_controls, text="Permutation:").grid(
            row=3, column=0, sticky=tk.W, padx=(0, 4), pady=(6, 0)
        )
        ttk.Entry(top_controls, textvariable=self.perm_var, width=22).grid(
            row=3, column=1, sticky=tk.W, pady=(6, 0)
        )
        ttk.Label(top_controls, text="Mode:").grid(
            row=3, column=2, sticky=tk.E, padx=(4, 4), pady=(6, 0)
        )
        ttk.Combobox(
            top_controls,
            textvariable=self.rev_mode_var,
            values=["reversals", "pancake", "counts"],
            state="readonly",
            width=11,
        ).grid(row=3, column=3, sticky=tk.W, pady=(6, 0))
        ttk.Label(top_controls, text="Jobs:").grid(
            row=3, column=4, sticky=tk.E, padx=(4, 4), pady=(6, 0)
        )
        ttk.Entry(top_controls, textvariable=self.jobs_var, width=8).grid(
            row=3, column=5, sticky=tk.W, pady=(6, 0)
        )

        ttk.Button(top_controls, text="Render All", command=self.draw_all).grid(
            row=0, column=6, rowspan=4, padx=(12, 2), sticky=tk.NS
        )

        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(fill=tk.BOTH, expand=True, padx=10, pady=(0, 6))

        self.tabs = {}
        self.canvases = {}
        self.summaries = {}

        for key, title in [
            ("restriction", "Restriction Map"),
            ("gc", "GC Sliding Window"),
            ("motif", "Motif Logo"),
            ("perm", "Permutation Diagram"),
        ]:
            frame = ttk.Frame(self.notebook, padding=6)
            self.notebook.add(frame, text=title)
            summary = ttk.Label(frame, text="", anchor=tk.W)
            summary.pack(fill=tk.X, pady=(0, 4))
            canvas = tk.Canvas(frame, bg="white", highlightthickness=1, highlightbackground="#cccccc")
            canvas.pack(fill=tk.BOTH, expand=True)
            canvas.bind("<Configure>", lambda _e, k=key: self._redraw_tab(k))
            self.tabs[key] = frame
            self.canvases[key] = canvas
            self.summaries[key] = summary

        status_bar = ttk.Label(self.root, textvariable=self.status_var, relief=tk.SUNKEN, anchor=tk.W)
        status_bar.pack(fill=tk.X, side=tk.BOTTOM, padx=10, pady=(0, 8))

    def _clean_dna(self):
        raw = self.dna_var.get().strip().upper()
        cleaned = "".join(ch for ch in raw if ch in "ACGT")
        return cleaned

    def load_fasta(self):
        path = filedialog.askopenfilename(
            filetypes=[("FASTA files", "*.fa *.fasta *.fna *.txt"), ("All files", "*.*")]
        )
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8") as fh:
                records = lab1_dna.parse_fasta(fh.read())
            if not records:
                messagebox.showwarning("FASTA", "No valid FASTA records found.")
                return
            first_seq = next(iter(records.values()))
            cleaned = "".join(ch for ch in first_seq.upper() if ch in "ACGT")
            self.dna_var.set(cleaned)
            self.draw_all()
        except Exception as exc:
            messagebox.showerror("Error", str(exc))

    def generate_random_dna(self):
        bases = list(lab6_motif_search.ALPHABET)
        length = max(20, len(self._clean_dna()) or 60)
        seq = "".join(self.rng.choice(bases) for _ in range(length))
        self.dna_var.set(seq)
        self.draw_all()

    def draw_all(self):
        for key in ("restriction", "gc", "motif", "perm"):
            self._redraw_tab(key)
        self.status_var.set(f"Rendered | Seed={SEED} | Jobs={self.jobs_var.get().strip()}")

    def _redraw_tab(self, key):
        try:
            if key == "restriction":
                self._draw_restriction_map()
            elif key == "gc":
                self._draw_gc_plot()
            elif key == "motif":
                self._draw_motif_logo()
            elif key == "perm":
                self._draw_permutation_diagram()
        except Exception as exc:
            self.summaries[key].config(text=f"Error: {exc}")

    def _draw_restriction_map(self):
        canvas = self.canvases["restriction"]
        canvas.delete("all")
        w = max(canvas.winfo_width(), 600)
        h = max(canvas.winfo_height(), 300)

        seq = self._clean_dna()
        enzyme = self.enzyme_var.get().strip().upper() or "GAATTC"
        try:
            offset = int(self.cut_offset_var.get().strip())
        except ValueError:
            offset = 1

        if not seq:
            self.summaries["restriction"].config(text="Empty DNA sequence.")
            return

        fragments = lab2_ops.digest(seq, enzyme, offset)
        cut_positions = []
        pos = 0
        for idx, frag in enumerate(fragments):
            if idx < len(fragments) - 1:
                pos += len(frag)
                cut_positions.append(pos)

        self.summaries["restriction"].config(
            text=f"Length={len(seq)} bp | Enzyme={enzyme} (offset={offset}) | Fragments={len(fragments)} | Lengths={[len(f) for f in fragments]}"
        )

        margin_x = 60
        bar_y = h // 2 - 20
        bar_h = 44
        usable_w = max(w - 2 * margin_x, 100)

        canvas.create_text(margin_x, 30, anchor=tk.W, text=f"Restriction Map ({enzyme})", font=("TkDefaultFont", 11, "bold"))
        canvas.create_rectangle(margin_x, bar_y, margin_x + usable_w, bar_y + bar_h, fill="#e8eef5", outline="#2b4c7e", width=2)

        colors = ["#6b9ac4", "#97d8c4", "#f4b942", "#ee964b", "#a390e4"]
        cur_bp = 0
        for idx, frag in enumerate(fragments):
            flen = len(frag)
            x1 = margin_x + (cur_bp / len(seq)) * usable_w
            x2 = margin_x + ((cur_bp + flen) / len(seq)) * usable_w
            canvas.create_rectangle(x1 + 1, bar_y + 2, x2 - 1, bar_y + bar_h - 2, fill=colors[idx % len(colors)], outline="")
            if x2 - x1 > 34:
                canvas.create_text((x1 + x2) / 2, bar_y + bar_h / 2, text=f"{flen}bp", font=("TkDefaultFont", 9, "bold"))
            cur_bp += flen

        for cut in cut_positions:
            cx = margin_x + (cut / len(seq)) * usable_w
            canvas.create_line(cx, bar_y - 24, cx, bar_y + bar_h + 24, fill="#c0392b", width=2, dash=(4, 2))
            canvas.create_text(cx, bar_y - 32, text=f"{cut}", fill="#c0392b", font=("TkDefaultFont", 9, "bold"))

        canvas.create_text(margin_x, bar_y + bar_h + 44, anchor=tk.W, text="0 bp", font=("TkDefaultFont", 9))
        canvas.create_text(margin_x + usable_w, bar_y + bar_h + 44, anchor=tk.E, text=f"{len(seq)} bp", font=("TkDefaultFont", 9))

    def _draw_gc_plot(self):
        canvas = self.canvases["gc"]
        canvas.delete("all")
        w = max(canvas.winfo_width(), 600)
        h = max(canvas.winfo_height(), 300)

        seq = self._clean_dna()
        try:
            win = max(1, int(self.window_var.get().strip()))
        except ValueError:
            win = 10

        if not seq:
            self.summaries["gc"].config(text="Empty DNA sequence.")
            return

        overall_gc = lab1_dna.gc_content(seq) * 100.0
        if len(seq) <= win:
            values = [lab1_dna.gc_content(seq) * 100.0]
        else:
            values = [
                lab1_dna.gc_content(seq[i : i + win]) * 100.0
                for i in range(len(seq) - win + 1)
            ]

        self.summaries["gc"].config(
            text=f"Overall GC={overall_gc:.2f}% | Window={win} bp | Points={len(values)} | Min={min(values):.1f}% | Max={max(values):.1f}%"
        )

        left, right, top, bottom = 65, w - 35, 45, h - 50
        plot_w = max(right - left, 100)
        plot_h = max(bottom - top, 100)

        canvas.create_rectangle(left, top, right, bottom, outline="#888888", width=1)
        for pct in (0, 25, 50, 75, 100):
            y = bottom - (pct / 100.0) * plot_h
            canvas.create_line(left, y, right, y, fill="#eeeeee")
            canvas.create_text(left - 8, y, anchor=tk.E, text=f"{pct}%", font=("TkDefaultFont", 8))

        if len(values) == 1:
            y = bottom - (values[0] / 100.0) * plot_h
            canvas.create_line(left, y, right, y, fill="#1f77b4", width=2)
        else:
            coords = []
            for idx, val in enumerate(values):
                x = left + (idx / (len(values) - 1)) * plot_w
                y = bottom - (val / 100.0) * plot_h
                coords.extend([x, y])
            canvas.create_line(*coords, fill="#1f77b4", width=2)

        canvas.create_text(left + plot_w / 2, bottom + 24, text="Window Start Index", font=("TkDefaultFont", 9))

    def _draw_motif_logo(self):
        canvas = self.canvases["motif"]
        canvas.delete("all")
        w = max(canvas.winfo_width(), 600)
        h = max(canvas.winfo_height(), 300)

        seqs = [s.strip().upper() for s in self.seqs_var.get().split(",") if s.strip()]
        seqs = ["".join(ch for ch in s if ch in "ACGT") for s in seqs if any(ch in "ACGT" for ch in s)]
        try:
            k = max(1, int(self.motif_len_var.get().strip()))
        except ValueError:
            k = 4

        if not seqs or any(len(s) < k for s in seqs):
            self.summaries["motif"].config(text="Provide valid DNA sequences with length >= motif length.")
            return

        try:
            jobs = max(1, int(self.jobs_var.get().strip()))
        except ValueError:
            jobs = 1

        best_motif, best_dist = bonus_parallel.parallel_brute_force_motif(seqs, k, jobs=jobs)
        starts = [s.find(best_motif) + 1 if s.find(best_motif) >= 0 else 1 for s in seqs]
        score = lab5_motif_score.consensus_score(seqs, starts, k)

        self.summaries["motif"].config(
            text=f"Best Motif={best_motif} | Total Hamming Dist={best_dist} | Consensus Score={score}"
        )

        col_w = min(90, max(45, (w - 100) // max(k, 1)))
        total_w = col_w * k
        start_x = (w - total_w) // 2
        top_y = 55
        max_h = max(h - 120, 100)
        base_colors = {"A": "#2ecc71", "C": "#3498db", "G": "#f39c12", "T": "#e74c3c"}

        for col in range(k):
            col_bases = [s[col] for s in seqs]
            counts = {b: col_bases.count(b) for b in "ACGT"}
            ordered = sorted(counts.items(), key=lambda item: (item[1], item[0]))
            cur_y = top_y + max_h
            x_left = start_x + col * col_w + 6
            x_right = start_x + (col + 1) * col_w - 6

            for base, cnt in ordered:
                if cnt == 0:
                    continue
                frac = cnt / len(seqs)
                box_h = frac * max_h
                y_top = cur_y - box_h
                canvas.create_rectangle(x_left, y_top, x_right, cur_y, fill=base_colors[base], outline="white")
                if box_h >= 14:
                    canvas.create_text(
                        (x_left + x_right) / 2,
                        (y_top + cur_y) / 2,
                        text=f"{base} ({frac:.0%})",
                        fill="white",
                        font=("TkDefaultFont", 8, "bold"),
                    )
                cur_y = y_top

            canvas.create_text((x_left + x_right) / 2, top_y + max_h + 18, text=f"Pos {col + 1}", font=("TkDefaultFont", 9))

    def _draw_permutation_diagram(self):
        canvas = self.canvases["perm"]
        canvas.delete("all")
        w = max(canvas.winfo_width(), 600)
        h = max(canvas.winfo_height(), 300)

        try:
            perm = [int(tok) for tok in self.perm_var.get().replace(",", " ").split() if tok.strip()]
        except ValueError:
            perm = []

        if not perm:
            self.summaries["perm"].config(text="Enter an integer permutation, e.g. 3 1 4 2 5.")
            return

        mode = self.rev_mode_var.get()
        if mode == "pancake":
            flips = lab7_rearrangements.pancake_sort(perm)
            self.summaries["perm"].config(text=f"Pancake flips ({len(flips)}): {flips}")
            steps_display = [tuple(perm)]
            cur = tuple(perm)
            for size in flips:
                cur = lab7_rearrangements.reverse(cur, 1, size)
                steps_display.append(cur)
        elif mode == "counts":
            try:
                jobs = max(1, int(self.jobs_var.get().strip()))
            except ValueError:
                jobs = 1
            counts = bonus_parallel.reversal_distance_counts(len(perm), jobs=jobs)
            self.summaries["perm"].config(text=f"Reversal distance counts (n={len(perm)}): {counts}")
            steps_display = [tuple(perm)]
        else:
            moves = lab7_rearrangements.simple_reversal_sort(perm)
            self.summaries["perm"].config(text=f"Greedy reversals ({len(moves)}): {[m for m, _ in moves]}")
            steps_display = [tuple(perm)] + [st for _, st in moves]

        row_h = min(46, max(28, (h - 80) // max(len(steps_display), 1)))
        cell_w = min(56, max(32, (w - 120) // max(len(perm), 1)))
        start_x = max(40, (w - len(perm) * cell_w) // 2)
        start_y = 45

        for r_idx, state in enumerate(steps_display):
            y = start_y + r_idx * row_h
            canvas.create_text(start_x - 12, y + cell_w * 0.35, anchor=tk.E, text=f"Step {r_idx}:", font=("TkDefaultFont", 8))
            for c_idx, val in enumerate(state):
                x1 = start_x + c_idx * cell_w
                x2 = x1 + cell_w - 4
                y2 = y + min(cell_w - 4, row_h - 6)
                is_sorted = (c_idx + 1) == val
                fill = "#d4efdf" if is_sorted else "#ebf5fb"
                canvas.create_rectangle(x1, y, x2, y2, fill=fill, outline="#5d6d7e")
                canvas.create_text((x1 + x2) / 2, (y + y2) / 2, text=str(val), font=("TkDefaultFont", 9, "bold"))


def main():
    root = tk.Tk()
    BioToolkitGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()