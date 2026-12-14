# -*- coding: utf-8 -*-
"""Figura 7 (turquesterona): poses de docking no sitio ortosterico contra o ligante cristalografico, no padrao 3D do artigo do SNC
(cartoon translucido, residuos do bolso coloridos por tipo, superficie do bolso; turquesterona em laranja, ligante cristalografico em cinza).
Melhor modo no sitio; se nenhum modo ocupa o sitio, mostra-se o melhor modo em qualquer lugar da caixa, marcado como 'outside the site' (mesmo criterio da figura antiga).
Uso: python fig7_poses.py render   (PyMOL, gera os paineis)    |    python fig7_poses.py montar   (matplotlib, monta a figura)"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
import os, sys, glob, json
sys.path.insert(0, os.path.join(HERE, "..", "figuras"))
import numpy as np
from acommon import *
S = os.path.join(BASE, "codigo", "docking", "estudos", "ecdisteroides_dht_prostata")
import acommon; acommon.OUT = os.path.join(BASE, "Entrega_turquesterona_rato_prostata", "Figuras")
PAN = os.path.join(BASE, "logs", "paineis_fig6_rato"); os.makedirs(PAN, exist_ok=True)
PANELS = [("Ar", "1I37", "DHT", "AR (rat)", "DHT"), ("Hsd11b1", "1Y5R", "C0R", "HSD11B1 (mouse orthologue)", "corticosterone")]
SZ = {"pose": (1560, 1150), "closeup": (1560, 1150)}
RESGRP = {"hyd": "ALA+VAL+LEU+ILE+MET+PHE+TRP+PRO", "pol": "SER+THR+ASN+GLN+TYR+HIS+GLY+CYS", "pos": "ARG+LYS", "neg": "ASP+GLU"}
RESCOL = {"hyd": "0xe9c46a", "pol": "0x7fcdbb", "pos": "0x6f8fff", "neg": "0xff8a8a"}

def parse(path):
    models, cur, aff = [], [], None
    for ln in open(path):
        if ln.startswith("REMARK VINA RESULT:"): aff = float(ln.split()[3])
        elif ln.startswith(("ATOM", "HETATM")): cur.append(ln)
        elif ln.startswith("ENDMDL"): models.append((aff, cur)); cur = []
    return models
def xyz(lines): return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines if not l[77:79].strip().startswith("H")])
def best_pose(gene, tag, ref):
    cand_in, cand_any = [], []
    for f in glob.glob(os.path.join(S, "results", f"{gene}_{tag}_seed*.pdbqt")):
        for aff, ls in parse(f):
            x = xyz(ls); d = np.linalg.norm(x[:, None, :] - ref[None, :, :], axis=2)
            ok = int((d.min(1) <= 2.5).sum()) >= 5 or float((d.min(0) <= 2.5).mean()) >= 0.25
            (cand_in if ok else cand_any).append((aff, ls))
    pool = cand_in if cand_in else cand_any
    aff, ls = min(pool, key=lambda z: z[0]); return aff, ls, bool(cand_in)
ELEM = {"A": "C", "OA": "O", "NA": "N", "SA": "S", "HD": "H"}
def write_pdb(ls, p):
    with open(p, "w") as fh:
        for l in ls:
            el = ELEM.get(l[77:79].strip(), l[77:79].strip()[:1])
            fh.write(l[:54] + "  1.00  0.00          " + el.rjust(2) + "\n")
        fh.write("END\n")

def render():
    import pymol
    pymol.finish_launching(["pymol", "-qc"])
    from pymol import cmd
    info = {}
    for gene, pdb, refn, ttl, refl in PANELS:
        refpdb = os.path.join(S, "ligands", f"ref_{gene}_{refn}.pdb")
        refxyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(refpdb) if l.startswith("HETATM")])
        aff, ls, insite = best_pose(gene, "TUR", refxyz); tp = os.path.join(PAN, f"{gene}_TUR.pdb"); write_pdb(ls, tp)
        info[gene] = dict(aff=aff, insite=insite)
        for kind in ("pose", "closeup"):
            cmd.reinitialize(); cmd.bg_color("white")
            cmd.set_color("c_tur", [0.835, 0.369, 0.0]); cmd.set_color("c_ref", [0.38, 0.38, 0.38])
            for k, v in dict(ray_opaque_background=1, ray_shadows=0, antialias=2, ray_trace_mode=0, depth_cue=0, specular=0.2, cartoon_fancy_helices=1, cartoon_smooth_loops=1,
                             cartoon_side_chain_helper=1, valence=0, two_sided_lighting=1, surface_quality=1, transparency_mode=2).items(): cmd.set(k, v)
            cmd.load(os.path.join(S, "receptors", f"{gene}_{pdb}_prot_H.pdb"), "rec"); cmd.load(refpdb, "ref"); cmd.load(tp, "tur")
            cmd.hide("everything"); cmd.remove("hydro"); cmd.show("cartoon", "rec and polymer")
            chains = cmd.get_chains("rec and polymer")
            if len(chains) > 1:
                for i, ch in enumerate(chains): cmd.color(["0x8fc1e8", "0xf6b98f", "0xa7d9a0", "0xd2b4e0"][i % 4], f"rec and polymer and chain {ch}")
            else:
                cmd.dss("rec"); cmd.color("0xd4d4d4", "rec and polymer"); cmd.color("0x84b4e6", "rec and polymer and ss H"); cmd.color("0xf2a97a", "rec and polymer and ss S")
            cmd.set("cartoon_transparency", 0.6 if kind == "closeup" else 0.55)
            for tag, col, rad in (("tur", "c_tur", 0.30), ("ref", "c_ref", 0.22)):
                cmd.show("sticks", tag); cmd.color(col, f"{tag} and elem C"); cmd.util.cnc(tag); cmd.set("stick_radius", rad, tag)
            allt = "(tur or ref)"
            cmd.select("pocket", f"byres (rec and polymer within 4.5 of {allt})"); cmd.show("sticks", "pocket and sidechain")
            cmd.color("grey82", "pocket and elem C"); cmd.util.cnc("pocket and sidechain"); cmd.set("stick_radius", 0.11, "pocket"); cmd.hide("everything", "hydro")
            for k, col in RESCOL.items(): cmd.color(col, f"pocket and elem C and resn {RESGRP[k]}")
            if kind == "pose":
                cmd.select("surfsel", f"byres (rec and polymer within 7 of {allt})"); cmd.show("surface", "surfsel")
                cmd.set("surface_color", "white", "surfsel"); cmd.set("transparency", 0.62, "surfsel")
                for k, col in RESCOL.items(): cmd.set("surface_color", col, f"surfsel and resn {RESGRP[k]}")
                cmd.orient(allt); cmd.zoom(allt, 9.0); cmd.clip("slab", 40, allt)
            else:
                cmd.orient(allt); cmd.zoom(allt, 5.0); cmd.clip("slab", 20, allt)
            w, h = SZ[kind]; cmd.ray(w, h); cmd.png(os.path.join(PAN, f"{kind}_{gene}.png"), dpi=300)
            print("renderizado", kind, gene, flush=True)
    json.dump(info, open(os.path.join(PAN, "info.json"), "w"))
    cmd.quit()

def montar():
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    info = json.load(open(os.path.join(PAN, "info.json")))
    PW, PH = 3.05, 3.05 * 1150 / 1560
    TOP = 0.35; GAP = 0.78
    H = TOP + 2 * (PH + GAP) + 0.45
    fig = newfig(H)
    for r, (gene, pdb, refn, ttl, refl) in enumerate(PANELS):
        y = TOP + r * (PH + GAP)
        i = info[gene]
        letter(fig, 0.0, y - 0.35 + 0.0, "AB"[r])
        ftext(fig, 0.3, y - 0.33, f"{ttl} · {pdb}", fontsize=FT, fontweight="bold")
        ftext(fig, 0.3, y - 0.14, f"turkesterone {i['aff']:.1f} kcal mol$^{{-1}}$ ".replace("-", "\u2212", 1) if False else "turkesterone \u2212" + f"{abs(i['aff']):.1f} kcal mol$^{{-1}}$ " + ("(best mode in the site)" if i["insite"] else "(no mode in the site: best mode anywhere in the box)") + f" · {refl} = crystal ligand",
              fontsize=F2, color=INK2)
        for c, kind in enumerate(("pose", "closeup")):
            ax = axin(fig, 0.05 + c * (PW + 0.1), y + 0.05, PW, PH); ax.imshow(Image.open(os.path.join(PAN, f"{kind}_{gene}.png"))); bare(ax)
            for sp in ax.spines.values(): sp.set_visible(True); sp.set_edgecolor("#d0d0d0"); sp.set_linewidth(0.6)
            ftext(fig, 0.05 + c * (PW + 0.1) + 0.05, y + 0.08, {"pose": "binding site", "closeup": "close-up"}[kind], fontsize=F2 - 0.4, color=INK2)
    yl = TOP + 2 * (PH + GAP) - 0.42
    items = [("turkesterone", "#D55E00"), ("crystal ligand", "#5f5f5f"), ("hydrophobic", "#e9c46a"), ("polar", "#7fcdbb"), ("positive", "#6f8fff"), ("negative", "#ff8a8a")]
    xx = 0.1
    ftext(fig, xx, yl, "Sticks:", fontsize=F2, fontweight="bold"); xx += 0.45
    for k, (nm, c) in enumerate(items):
        if k == 2: xx = 0.1; yl += 0.2; ftext(fig, xx, yl, "Pocket residues:", fontsize=F2, fontweight="bold"); xx += 1.0
        fig.patches.append(Rectangle((xx / W, 1 - (yl + 0.1) / H), 0.1 / W, 0.1 / H, transform=fig.transFigure, fc=c, ec="none")); ftext(fig, xx + 0.15, yl - 0.005, nm, fontsize=F2); xx += 0.3 + 0.07 * len(nm)
    save(fig, "Fig6_poses_docking_rato")

if __name__ == "__main__":
    {"render": render, "montar": montar}[sys.argv[1]]()
