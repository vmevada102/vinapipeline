#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Visual grid-box editor for AutoDock Vina.

Shows the receptor in three orthogonal views (X-Y, X-Z, Y-Z) and a rotatable 3D view, with the search box
drawn on top. Drag inside a box to move it, drag an edge or corner to resize it, or type the numbers.
Protein atoms inside the box are highlighted. The values are shared with the GUI's config fields,
so "Save config" there (or the button here) writes them to <receptor>_config.txt.

Used by vina_gui.py (tab 4, "Visual box editor"); can also be run alone:
    python scripts/box_editor.py receptors/1err.pdbqt [--ligand ligand.pdb]
"""
import argparse
import sys
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import numpy as np

KEYS_C = ("center_x", "center_y", "center_z")
KEYS_S = ("size_x", "size_y", "size_z")
VIEWS = (("XY", 0, 1, "Top view  (X – Y)"), ("XZ", 0, 2, "Front view  (X – Z)"), ("YZ", 1, 2, "Side view  (Y – Z)"))
MIN_SIZE = 4.0
VOL_WARN = 27000.0      # 30 x 30 x 30 A


def read_atoms(path, heavy_only=True):
    """Coordinates, element letters and a C-alpha mask from a PDB / PDBQT file."""
    xyz, el, ca = [], [], []
    with open(path, errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")) or len(line) < 54:
                continue
            try:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            except ValueError:
                continue
            name = line[12:16].strip()
            typ = line[77:79].strip() if len(line) > 78 else ""
            e = (typ or name.lstrip("0123456789"))[:1].upper()
            if typ.upper() in ("HD", "H") or (not typ and name[:1] == "H"):
                if heavy_only:
                    continue
                e = "H"
            if typ.upper() == "A":
                e = "C"
            xyz.append((x, y, z))
            el.append(e)
            ca.append(name == "CA")
    return np.array(xyz, float).reshape(-1, 3), np.array(el), np.array(ca, bool)


COL = {"C": "#9a9a9a", "N": "#3050f8", "O": "#e8202a", "S": "#d8c000", "P": "#ff8000"}


class BoxEditor(tk.Toplevel):
    def __init__(self, master, receptor_file, name, cvars, on_save=None, ligand_file=None):
        super().__init__(master)
        import matplotlib
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
        from matplotlib.figure import Figure
        from matplotlib.lines import Line2D
        from matplotlib.patches import Rectangle
        from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  (registers the 3d projection)

        self.title(f"Visual grid box  –  {name}")
        self.geometry("1280x820")
        self.cv = cvars                      # StringVars: center_x/y/z, size_x/y/z (shared with the main window)
        self.on_save = on_save
        self.name = name
        self.xyz, self.el, self.ca = read_atoms(receptor_file)
        if len(self.xyz) == 0:
            self.destroy()
            raise ValueError(f"no atoms found in {receptor_file}")
        self.lig = np.zeros((0, 3))
        self.drag = None
        self._busy = False
        self.lo = self.xyz.min(0) - 8.0
        self.hi = self.xyz.max(0) + 8.0

        # ---- figure
        self.fig = Figure(figsize=(9, 8), dpi=100)
        self.fig.subplots_adjust(left=0.07, right=0.98, bottom=0.06, top=0.95, wspace=0.18, hspace=0.22)
        self.axes2d, self.rects, self.handles, self.s_in, self.s_out, self.s_lig, self.ca_lines = {}, {}, {}, {}, {}, {}, {}
        for k, (key, i, j, title) in enumerate(VIEWS):
            ax = self.fig.add_subplot(2, 2, k + 1)
            ax.set_title(title, fontsize=10)
            ax.set_xlabel("xyz"[i] + " (Å)", fontsize=8)
            ax.set_ylabel("xyz"[j] + " (Å)", fontsize=8)
            ax.tick_params(labelsize=7)
            cols = [COL.get(e, "#9a9a9a") for e in self.el]
            self.s_out[key] = ax.scatter(self.xyz[:, i], self.xyz[:, j], s=3, c=cols, alpha=0.55, linewidths=0, zorder=1)
            self.s_in[key] = ax.scatter([], [], s=5, c="#ff7a00", linewidths=0, zorder=2)
            self.s_lig[key] = ax.scatter([], [], s=14, c="#00b050", edgecolors="k", linewidths=0.3, zorder=4)
            cax = self.xyz[self.ca]
            (self.ca_lines[key],) = ax.plot(cax[:, i], cax[:, j], color="#555", lw=0.6, alpha=0.6, zorder=1) if len(cax) > 1 \
                else ax.plot([], [])
            self.rects[key] = ax.add_patch(Rectangle((0, 0), 1, 1, fill=False, ec="#d00000", lw=2, zorder=5))
            (self.handles[key],) = ax.plot([], [], "s", ms=6, mfc="white", mec="#d00000", zorder=6)
            ax.set_xlim(self.lo[i], self.hi[i])
            ax.set_ylim(self.lo[j], self.hi[j])
            ax.set_aspect("equal", adjustable="box")
            ax.grid(alpha=0.25, lw=0.5)
            self.axes2d[key] = (ax, i, j)
        self.ax3 = self.fig.add_subplot(2, 2, 4, projection="3d")
        self.ax3.set_title("3D view  (drag to rotate)", fontsize=10)
        step = max(1, len(self.xyz) // 2500)
        p = self.xyz[::step]
        self.ax3.scatter(p[:, 0], p[:, 1], p[:, 2], s=2, c=[COL.get(e, "#9a9a9a") for e in self.el[::step]], alpha=0.35, linewidths=0)
        self.s3_lig = self.ax3.scatter([], [], [], s=14, c="#00b050", edgecolors="k", linewidths=0.3)
        self.box3 = [self.ax3.plot([0, 0], [0, 0], [0, 0], color="#d00000", lw=1.8)[0] for _ in range(12)]
        for lab, f in zip("xyz", (self.ax3.set_xlabel, self.ax3.set_ylabel, self.ax3.set_zlabel)):
            f(lab, fontsize=8)
        self.ax3.tick_params(labelsize=6)
        try:
            self.ax3.set_box_aspect(tuple(self.hi - self.lo))
        except Exception:  # noqa: BLE001
            pass

        # ---- layout: figure on the left, controls on the right
        left = ttk.Frame(self)
        left.pack(side="left", fill="both", expand=True)
        self.canvas = FigureCanvasTkAgg(self.fig, master=left)
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        self.toolbar = NavigationToolbar2Tk(self.canvas, left, pack_toolbar=False)
        self.toolbar.pack(side="bottom", fill="x")
        side = ttk.Frame(self, padding=10)
        side.pack(side="right", fill="y")
        self._build_side(side)

        c = self.canvas.mpl_connect
        c("button_press_event", self._press)
        c("motion_notify_event", self._motion)
        c("button_release_event", self._release)
        for v in self.cv.values():
            v.trace_add("write", lambda *_a: self.refresh())
        if ligand_file:
            self.load_ligand(ligand_file)
        self.refresh(full=True)
        self.protocol("WM_DELETE_WINDOW", self.destroy)

    # ------------------------------------------------------------------ side panel
    def _build_side(self, f):
        ttk.Label(f, text=self.name, font=("TkDefaultFont", 12, "bold")).pack(anchor="w")
        ttk.Label(f, text=f"{len(self.xyz)} heavy atoms", foreground="#666").pack(anchor="w", pady=(0, 8))
        box = ttk.LabelFrame(f, text="Box (Å)", padding=8)
        box.pack(fill="x")
        for r, (kc, ks) in enumerate(zip(KEYS_C, KEYS_S)):
            ttk.Label(box, text=kc).grid(row=r, column=0, sticky="w", pady=2)
            ttk.Spinbox(box, from_=-999, to=999, increment=1.0, width=9, textvariable=self.cv[kc]).grid(row=r, column=1, padx=6)
            ttk.Label(box, text=ks).grid(row=r, column=2, sticky="w", padx=(10, 0))
            ttk.Spinbox(box, from_=MIN_SIZE, to=200, increment=1.0, width=9, textvariable=self.cv[ks]).grid(row=r, column=3, padx=6)
        self.info = tk.StringVar()
        self.info_lbl = ttk.Label(f, textvariable=self.info, justify="left", wraplength=330)
        self.info_lbl.pack(anchor="w", pady=8)

        fit = ttk.LabelFrame(f, text="Place the box", padding=8)
        fit.pack(fill="x", pady=4)
        ttk.Button(fit, text="Centre on protein", command=self.centre_protein).pack(fill="x", pady=2)
        ttk.Button(fit, text="Whole protein (blind docking)", command=self.whole_protein).pack(fill="x", pady=2)
        ttk.Button(fit, text="Around a ligand file…", command=lambda: self.ligand_box(True)).pack(fill="x", pady=2)
        fr = ttk.Frame(fit)
        fr.pack(fill="x", pady=2)
        ttk.Label(fr, text="padding around ligand (Å)").pack(side="left")
        self.pad = tk.StringVar(value="5")
        ttk.Spinbox(fr, from_=0, to=30, increment=1, width=5, textvariable=self.pad).pack(side="left", padx=6)
        ttk.Button(fit, text="Show a reference ligand…", command=lambda: self.ligand_box(False)).pack(fill="x", pady=2)
        ttk.Button(fit, text="Clear reference ligand", command=self.clear_ligand).pack(fill="x", pady=2)

        view = ttk.LabelFrame(f, text="View", padding=8)
        view.pack(fill="x", pady=4)
        self.show_ca = tk.BooleanVar(value=True)
        ttk.Checkbutton(view, text="Cα trace", variable=self.show_ca, command=self.refresh).pack(anchor="w")
        self.show_in = tk.BooleanVar(value=True)
        ttk.Checkbutton(view, text="Highlight atoms inside the box", variable=self.show_in, command=self.refresh).pack(anchor="w")
        ttk.Button(view, text="Reset zoom", command=self.reset_view).pack(fill="x", pady=(6, 0))

        ttk.Button(f, text="Save config for this receptor", command=self.save).pack(fill="x", pady=(10, 2))
        ttk.Button(f, text="Close", command=self.destroy).pack(fill="x")
        ttk.Label(f, justify="left", foreground="#555", wraplength=330, text=(
            "Mouse (2D views): drag inside the red box to move it, drag an edge or a corner to resize it. "
            "Use the toolbar's magnifier to zoom (drag is paused while a toolbar tool is active). "
            "Orange atoms are inside the box, green is the reference ligand.\n"
            "Rule of thumb: the box should cover the binding site plus ~5 Å all round; boxes above 30 Å per side "
            "need a higher exhaustiveness (16–32).")).pack(anchor="w", pady=(10, 0))

    # ------------------------------------------------------------------ values
    def values(self):
        try:
            c = np.array([float(self.cv[k].get()) for k in KEYS_C])
            s = np.array([float(self.cv[k].get()) for k in KEYS_S])
        except ValueError:
            return None
        return c, np.maximum(s, MIN_SIZE)

    def set_values(self, c, s):
        self._busy = True
        try:
            for k, v in zip(KEYS_C, c):
                self.cv[k].set(f"{v:.3f}")
            for k, v in zip(KEYS_S, s):
                self.cv[k].set(f"{max(v, MIN_SIZE):.1f}")
        finally:
            self._busy = False
        self.refresh()

    # ------------------------------------------------------------------ drawing
    def refresh(self, full=False):
        if self._busy:
            return
        val = self.values()
        if val is None:
            return
        c, s = val
        lo, hi = c - s / 2, c + s / 2
        inside = np.all((self.xyz >= lo) & (self.xyz <= hi), axis=1)
        showin = self.show_in.get()
        for key, (ax, i, j) in self.axes2d.items():
            r = self.rects[key]
            r.set_xy((lo[i], lo[j]))
            r.set_width(s[i])
            r.set_height(s[j])
            xs = [lo[i], c[i], hi[i], lo[i], hi[i], lo[i], c[i], hi[i]]
            ys = [lo[j], lo[j], lo[j], c[j], c[j], hi[j], hi[j], hi[j]]
            self.handles[key].set_data(xs, ys)
            pin = self.xyz[inside] if showin else np.zeros((0, 3))
            self.s_in[key].set_offsets(pin[:, [i, j]])
            self.ca_lines[key].set_visible(self.show_ca.get())
            if full:
                self.s_lig[key].set_offsets(self.lig[:, [i, j]] if len(self.lig) else np.zeros((0, 2)))
        corners = [(x, y, z) for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]
        edges = [(a, b) for a in range(8) for b in range(a + 1, 8) if sum(u != v for u, v in zip(corners[a], corners[b])) == 1]
        for ln, (a, b) in zip(self.box3, edges):
            ln.set_data_3d([corners[a][0], corners[b][0]], [corners[a][1], corners[b][1]], [corners[a][2], corners[b][2]])
        if full and len(self.lig):
            self.s3_lig._offsets3d = (self.lig[:, 0], self.lig[:, 1], self.lig[:, 2])
        vol = float(np.prod(s))
        txt = f"Atoms inside the box: {int(inside.sum())} of {len(self.xyz)}\nVolume: {vol:,.0f} Å³   ({s[0]:.0f} × {s[1]:.0f} × {s[2]:.0f} Å)"
        warn = vol > VOL_WARN or inside.sum() == 0
        if inside.sum() == 0:
            txt += "\nThe box is empty: move it onto the protein."
        elif vol > VOL_WARN:
            txt += "\nLarge box: use exhaustiveness 16–32."
        self.info.set(txt)
        self.info_lbl.configure(foreground="#b00020" if warn else "#1a1a1a")
        self.canvas.draw_idle()

    def reset_view(self):
        for key, (ax, i, j) in self.axes2d.items():
            ax.set_xlim(self.lo[i], self.hi[i])
            ax.set_ylim(self.lo[j], self.hi[j])
        self.canvas.draw_idle()

    # ------------------------------------------------------------------ box placement helpers
    def centre_protein(self):
        v = self.values()
        s = v[1] if v else np.array([20.0, 20.0, 20.0])
        self.set_values((self.xyz.min(0) + self.xyz.max(0)) / 2, s)

    def whole_protein(self):
        ext = self.xyz.max(0) - self.xyz.min(0)
        self.set_values((self.xyz.min(0) + self.xyz.max(0)) / 2, ext + 10.0)

    def load_ligand(self, path):
        try:
            xyz, _, _ = read_atoms(path, heavy_only=True)
        except OSError as e:
            messagebox.showerror("Grid box", str(e), parent=self)
            return False
        if len(xyz) == 0:
            messagebox.showerror("Grid box", f"No ATOM/HETATM records in {path}\n(PDB or PDBQT files are supported).", parent=self)
            return False
        self.lig = xyz
        for key, (ax, i, j) in self.axes2d.items():
            self.s_lig[key].set_offsets(xyz[:, [i, j]])
        self.s3_lig._offsets3d = (xyz[:, 0], xyz[:, 1], xyz[:, 2])
        return True

    def ligand_box(self, fit):
        p = filedialog.askopenfilename(parent=self, title="Ligand (PDB or PDBQT)",
                                       filetypes=[("PDB / PDBQT", "*.pdb *.pdbqt *.ent"), ("All files", "*")])
        if not p or not self.load_ligand(p):
            return
        if fit:
            try:
                pad = float(self.pad.get())
            except ValueError:
                pad = 5.0
            ext = self.lig.max(0) - self.lig.min(0)
            self.set_values((self.lig.max(0) + self.lig.min(0)) / 2, np.maximum(ext + 2 * pad, 15.0))
        else:
            self.refresh(full=True)

    def clear_ligand(self):
        self.lig = np.zeros((0, 3))
        for key, (ax, i, j) in self.axes2d.items():
            self.s_lig[key].set_offsets(np.zeros((0, 2)))
        self.s3_lig._offsets3d = ([], [], [])
        self.canvas.draw_idle()

    def save(self):
        if self.on_save:
            self.on_save()

    # ------------------------------------------------------------------ mouse
    def _find_axes(self, event):
        for key, (ax, i, j) in self.axes2d.items():
            if event.inaxes is ax:
                return key, ax, i, j
        return None

    def _hit(self, ax, i, j, event, tol=9):
        """What is under the pointer: ('move',) / ('resize', sx, sy) with sx, sy in -1, 0, +1 / None."""
        v = self.values()
        if v is None:
            return None
        c, s = v
        x0, y0 = ax.transData.transform((c[i] - s[i] / 2, c[j] - s[j] / 2))
        x1, y1 = ax.transData.transform((c[i] + s[i] / 2, c[j] + s[j] / 2))
        xl, xh, yl, yh = min(x0, x1), max(x0, x1), min(y0, y1), max(y0, y1)
        px, py = event.x, event.y
        if not (xl - tol <= px <= xh + tol and yl - tol <= py <= yh + tol):
            return None
        sx = -1 if abs(px - xl) <= tol else (1 if abs(px - xh) <= tol else 0)
        sy = -1 if abs(py - yl) <= tol else (1 if abs(py - yh) <= tol else 0)
        if sx or sy:
            return ("resize", sx, sy)
        return ("move",)

    def _tool_active(self):
        return bool(getattr(self.toolbar, "mode", ""))

    def _press(self, event):
        if event.button != 1 or self._tool_active():
            return
        f = self._find_axes(event)
        if not f:
            return
        key, ax, i, j = f
        hit = self._hit(ax, i, j, event)
        if hit is None:
            return
        v = self.values()
        px, py = ax.transData.inverted().transform((event.x, event.y))
        self.drag = dict(ax=ax, i=i, j=j, hit=hit, p0=np.array([px, py]), c0=v[0].copy(), s0=v[1].copy())

    def _motion(self, event):
        d = self.drag
        if d is None:
            self._hover(event)
            return
        ax, i, j, hit = d["ax"], d["i"], d["j"], d["hit"]
        px, py = ax.transData.inverted().transform((event.x, event.y))
        c, s = d["c0"].copy(), d["s0"].copy()
        if hit[0] == "move":
            c[i] += px - d["p0"][0]
            c[j] += py - d["p0"][1]
        else:
            for axis, side, cur in ((i, hit[1], px), (j, hit[2], py)):
                if side == 0:
                    continue
                lo, hi = d["c0"][axis] - d["s0"][axis] / 2, d["c0"][axis] + d["s0"][axis] / 2
                if side < 0:
                    lo = min(cur, hi - MIN_SIZE)
                else:
                    hi = max(cur, lo + MIN_SIZE)
                c[axis], s[axis] = (lo + hi) / 2, hi - lo
        self.set_values(c, s)

    def _release(self, event):
        self.drag = None

    def _hover(self, event):
        f = self._find_axes(event)
        cur = ""
        if f and not self._tool_active():
            hit = self._hit(f[1], f[2], f[3], event)
            if hit:
                if hit[0] == "move":
                    cur = "fleur"
                else:
                    sx, sy = hit[1], hit[2]
                    cur = "sizing" if (sx and sy) else ("sb_h_double_arrow" if sx else "sb_v_double_arrow")
        try:
            self.canvas.get_tk_widget().configure(cursor=cur)
        except tk.TclError:
            pass


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("receptor", help="receptor .pdbqt or .pdb")
    ap.add_argument("--ligand", help="optional reference ligand (PDB / PDBQT)")
    ap.add_argument("--center", nargs=3, type=float, default=None)
    ap.add_argument("--size", nargs=3, type=float, default=[20, 20, 20])
    a = ap.parse_args()
    root = tk.Tk()
    root.withdraw()
    xyz, _, _ = read_atoms(a.receptor)
    ctr = a.center or list((xyz.min(0) + xyz.max(0)) / 2)
    cv = {k: tk.StringVar(value=f"{v:.3f}") for k, v in zip(KEYS_C, ctr)}
    cv.update({k: tk.StringVar(value=f"{v:.1f}") for k, v in zip(KEYS_S, a.size)})
    ed = BoxEditor(root, a.receptor, Path(a.receptor).stem, cv, on_save=lambda: print(
        "\n".join(f"{k} = {cv[k].get()}" for k in KEYS_C + KEYS_S)), ligand_file=a.ligand)
    ed.protocol("WM_DELETE_WINDOW", lambda: (print("\n".join(f"{k} = {cv[k].get()}" for k in KEYS_C + KEYS_S)), root.destroy()))
    root.mainloop()


if __name__ == "__main__":
    sys.exit(main())
