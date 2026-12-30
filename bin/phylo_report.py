#!/usr/bin/env python3
"""
phylo_report.py
---------------
Génère un rapport HTML interactif contenant :
  - Header avec logo HPSJ, titre, date
  - Tableau de contrôle qualité (couverture Qualimap + CheckM2)
  - Tableau d'identification taxonomique (Kraken2 + Bracken)
  - Tableau MLST
  - Arbre phylogénétique IQ-TREE enraciné au midpoint
  - Matrice de distances SNP pairwise
  - Footer avec versions des logiciels

Usage :
    python3 phylo_report.py \
        --fasta  snp_alignment.fasta \
        --tree   phylo_tree.treefile \
        --output report.html \
        --title  "Rapport SNP — HPSJ" \
        --kraken_dir  /path/to/bracken/reports \
        --mlst_dir    /path/to/mlst/reports \
        --qualimap_dir /path/to/qualimap/reports \
        --checkm2_dir  /path/to/checkm2/reports \
        --reference_name NOM_REFERENCE

Dépendances : biopython, plotly, pandas, numpy
"""

import argparse
import sys
import os
import re
import base64
import glob
from html import escape as _html_escape
from itertools import combinations
from datetime import date

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from Bio import Phylo


# Le logo vit dans assets/logo-hpsj.webp et non plus en base64 ici : il
# représentait 41% du script, noyant le code sous une ligne illisible. Il est
# lu au moment de la génération et embarqué dans le HTML, pour que le rapport
# reste autonome.
LOGO_DEFAUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "..", "assets", "logo-hpsj.webp")


def charger_logo(chemin):
    """
    Logo en base64, prêt à être embarqué dans une URL data:.

    Un logo introuvable ne doit pas faire échouer le rapport : on retourne
    une chaîne vide, l'en-tête s'affiche sans image.
    """
    try:
        with open(chemin, "rb") as fichier:
            return base64.b64encode(fichier.read()).decode("ascii")
    except OSError as erreur:
        print(f"      ATTENTION : logo illisible ({erreur}), en-tête sans image")
        return ""


# ─────────────────────────────────────────────────────────────────────────────
# 1. LECTURE DU FASTA ET CALCUL DES DISTANCES SNP
# ─────────────────────────────────────────────────────────────────────────────

def esc(valeur):
    """
    Échappe une valeur avant insertion dans le HTML.

    POURQUOI : noms de souches, d'espèces, schémas et allèles MLST viennent
    tous de fichiers produits en amont, eux-mêmes nommés d'après des fichiers
    d'entrée. Un « & » dans un nom d'espèce ou un chevron dans un identifiant
    de séquence ressortait tel quel et cassait le rendu du rapport — la pièce
    versée au dossier (constat R10).
    """
    return _html_escape(str(valeur), quote=True)


def read_fasta(path):
    sequences = {}
    current = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                current = line[1:].split()[0]
                sequences[current] = []
            elif current:
                sequences[current].append(line)
    return {k: "".join(v) for k, v in sequences.items()}


def compute_snp_distances(sequences):
    """
    Distances SNP pairwise, et nombre de positions sur lesquelles chacune a
    été calculée.

    POURQUOI retourner ce second décompte : une position où l'un des deux
    génomes porte N ou - ne peut pas être comparée et n'entre donc pas dans
    la distance. Le dénominateur varie alors d'une paire à l'autre, et deux
    distances ne sont plus directement comparables : 12 SNPs sur 900
    positions et 12 SNPs sur 1500 positions ne disent pas la même chose.
    Le cas critique est la case à 0 SNP, qui ne distingue pas « identiques
    sur tout l'alignement » de « identiques sur ce qu'on a pu comparer » —
    exactement la zone de décision en investigation d'épidémie.

    Le nombre brut de SNPs reste la grandeur attendue en épidémiologie : on
    ne normalise pas, on rend le dénominateur visible (voir le rapport HTML).
    """
    samples = list(sequences.keys())
    mat = pd.DataFrame(0, index=samples, columns=samples, dtype=int)
    compared = pd.DataFrame(0, index=samples, columns=samples, dtype=int)

    for s1, s2 in combinations(samples, 2):
        seq1 = sequences[s1].upper()
        seq2 = sequences[s2].upper()
        pairs = [
            (a, b)
            for a, b in zip(seq1, seq2)
            if a not in "N-" and b not in "N-"
        ]
        dist = sum(a != b for a, b in pairs)
        mat.loc[s1, s2] = mat.loc[s2, s1] = dist
        compared.loc[s1, s2] = compared.loc[s2, s1] = len(pairs)

    # Diagonale : une souche est comparable à elle-même sur toutes ses
    # positions renseignées. Cela évite un 0 trompeur dans l'infobulle.
    for s in samples:
        seq = sequences[s].upper()
        compared.loc[s, s] = sum(1 for a in seq if a not in "N-")

    return mat, compared


# ─────────────────────────────────────────────────────────────────────────────
# 2. ARBRE PHYLOGÉNÉTIQUE
# ─────────────────────────────────────────────────────────────────────────────

def load_and_root_tree(tree_path):
    tree = Phylo.read(tree_path, "newick")
    tree.root_at_midpoint()
    return tree


def has_bootstrap(tree):
    return any(
        c.confidence is not None
        for c in tree.find_clades()
        if not c.is_terminal()
    )


def get_tree_coords(tree):
    leaves = tree.get_terminals()
    leaf_y = {leaf: i for i, leaf in enumerate(leaves)}
    nodes = {}

    def assign_coords(clade, x_start):
        branch_length = clade.branch_length if clade.branch_length else 0.0
        x = x_start + branch_length
        if clade.is_terminal():
            y = leaf_y[clade]
        else:
            for child in clade.clades:
                assign_coords(child, x)
            child_ys = [nodes[child][1] for child in clade.clades]
            y = (min(child_ys) + max(child_ys)) / 2
        nodes[clade] = (x, y)

    tree.root.branch_length = 0.0
    assign_coords(tree.root, 0.0)
    return nodes, leaves


def build_tree_traces(tree, nodes, bootstrap=True):
    traces = []
    edge_x, edge_y = [], []

    def add_edges(clade):
        px, py = nodes[clade]
        for child in clade.clades:
            cx, cy = nodes[child]
            edge_x.extend([px, px, None])
            edge_y.extend([cy, py, None])
            edge_x.extend([px, cx, None])
            edge_y.extend([cy, cy, None])
            add_edges(child)

    add_edges(tree.root)
    traces.append(go.Scatter(
        x=edge_x, y=edge_y,
        mode="lines",
        line=dict(color="#2c3e50", width=1.8),
        hoverinfo="skip",
        showlegend=False
    ))

    leaf_x     = [nodes[c][0] for c in tree.get_terminals()]
    leaf_y_val = [nodes[c][1] for c in tree.get_terminals()]
    leaf_names = [c.name      for c in tree.get_terminals()]
    traces.append(go.Scatter(
        x=leaf_x, y=leaf_y_val,
        mode="markers+text",
        text=leaf_names,
        textposition="middle right",
        textfont=dict(size=11, color="#2c3e50"),
        marker=dict(size=7, color="#e74c3c"),
        hovertemplate="%{text}<extra></extra>",
        showlegend=False
    ))

    if bootstrap:
        bs_x, bs_y, bs_text, bs_colors = [], [], [], []
        for clade in tree.find_clades(order="level"):
            if not clade.is_terminal() and clade.confidence is not None:
                x, y = nodes[clade]
                val = clade.confidence
                bs_x.append(x)
                bs_y.append(y)
                bs_text.append(str(int(val)))
                bs_colors.append(
                    "#27ae60" if val >= 95 else
                    "#f39c12" if val >= 80 else
                    "#e74c3c"
                )
        if bs_x:
            traces.append(go.Scatter(
                x=bs_x, y=bs_y,
                mode="markers+text",
                text=bs_text,
                textposition="top center",
                textfont=dict(size=9),
                marker=dict(size=6, color=bs_colors, symbol="square"),
                hovertemplate="UFBoot : %{text}<extra></extra>",
                showlegend=False
            ))
    return traces


# ─────────────────────────────────────────────────────────────────────────────
# 3. RÉORDONNANCEMENT DE LA MATRICE
# ─────────────────────────────────────────────────────────────────────────────

def reorder_matrix(matrix, leaves):
    leaf_names = [c.name for c in leaves]
    common = [n for n in leaf_names if n in matrix.index]
    return matrix.loc[common, common]


# ─────────────────────────────────────────────────────────────────────────────
# 4. HEATMAP
# ─────────────────────────────────────────────────────────────────────────────

def fmt_milliers(valeur):
    """
    Séparateur de milliers en espace fine insécable, convention française.
    Python ne propose que la virgule ou le point, tous deux ambigus ici.
    """
    return f"{valeur:,}".replace(",", "\u202f")


def flagged_pairs(compared, min_fraction):
    """
    Paires comparées sur nettement moins de positions que la meilleure.

    Le seuil est relatif au maximum observé dans l'alignement plutôt
    qu'absolu : le nombre de positions dépend du jeu comparé et de la
    densité de SNPs, il n'existe pas de valeur universelle.
    """
    samples = list(compared.index)
    if not samples:
        return set(), 0
    best = int(compared.values.max())
    seuil = best * min_fraction
    marquees = {
        frozenset((s1, s2))
        for s1, s2 in combinations(samples, 2)
        if compared.loc[s1, s2] < seuil
    }
    return marquees, best


def build_heatmap_trace(matrix, compared=None, min_fraction=0.9):
    """
    Heatmap des distances SNP.

    `compared` porte le nombre de positions comparées par paire. Il apparaît
    dans l'infobulle, et les paires calculées sur trop peu de positions sont
    signalées par un astérisque : sans cela, deux cases côte à côte semblent
    comparables alors qu'elles ne reposent pas sur la même quantité de
    données (constat M1).
    """
    samples = list(matrix.index)
    z = matrix.values.tolist()
    max_val = float(matrix.values.max()) or 1.0

    marquees = set()
    if compared is not None:
        marquees, _ = flagged_pairs(compared, min_fraction)

    annotations = []
    for i, row in enumerate(samples):
        for j, col in enumerate(samples):
            val = int(matrix.iloc[i, j])
            norm_val = val / max_val
            marquee = frozenset((row, col)) in marquees
            couleur = "white" if norm_val > 0.6 else "#2c3e50"
            annotations.append(dict(
                x=col, y=row,
                # L'astérisque reste lisible même imprimé en noir et blanc,
                # ce qu'une simple couleur ne garantirait pas.
                text=f"{val}*" if marquee else str(val),
                showarrow=False,
                font=dict(size=10, color="#e67e22" if marquee else couleur)
            ))

    if compared is not None:
        # Les nombres sont pré-formatés ici plutôt que par Plotly : son
        # formateur mettrait un séparateur de milliers à l'anglaise (1,000),
        # qu'un lecteur francophone lit comme une décimale.
        textes = [[fmt_milliers(int(compared.loc[r, c])) for c in samples]
                  for r in samples]
        trace = go.Heatmap(
            z=z, x=samples, y=samples,
            customdata=textes,
            colorscale="Blues",
            reversescale=False,
            colorbar=dict(title=dict(text="SNPs", side="right"), len=0.6),
            hovertemplate=("%{y} vs %{x}<br><b>%{z} SNPs</b>"
                           "<br>sur %{customdata} positions comparées<extra></extra>"),
            showscale=True
        )
    else:
        trace = go.Heatmap(
            z=z, x=samples, y=samples,
            colorscale="Blues",
            reversescale=False,
            colorbar=dict(title=dict(text="SNPs", side="right"), len=0.6),
            hovertemplate="%{y} vs %{x}<br><b>%{z} SNPs</b><extra></extra>",
            showscale=True
        )
    return trace, annotations


# ─────────────────────────────────────────────────────────────────────────────
# 5. PARSERS DES FICHIERS QC
# ─────────────────────────────────────────────────────────────────────────────

def parse_bracken_reports(kraken_dir):
    """
    Lit les abondances Bracken (*.bracken.tsv) et retourne un dict :
    { sample_id: [(espece, pct), ...] }  — espèces >1% seulement
    Le pourcentage est la part des reads réattribués au rang espèce.
    """
    results = {}
    if not kraken_dir or not os.path.isdir(kraken_dir):
        return results

    for tsv_file in glob.glob(os.path.join(kraken_dir, "*.bracken.tsv")):
        sample_id = os.path.basename(tsv_file).replace(".bracken.tsv", "")
        species_list = []
        with open(tsv_file) as f:
            header = f.readline().strip().split("\t")
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < len(header):
                    continue
                row = dict(zip(header, parts))
                try:
                    pct = float(row["fraction_total_reads"]) * 100
                except (KeyError, ValueError):
                    continue
                if pct > 1.0:
                    species_list.append((row["name"].strip(), pct))
        # Trier par pourcentage décroissant
        species_list.sort(key=lambda x: -x[1])
        results[sample_id] = species_list
    return results


def parse_reference_species(kraken_dir, reference_name):
    """
    Espèce de la souche de référence à partir de la classification Kraken2
    de ses contigs (<ref>.ref_kraken2.report + <ref>.ref_kraken2.out).
    Chaque contig compte pour sa longueur : l'espèce retenue est celle qui
    couvre le plus de paires de bases. Retourne None si non classée.
    """
    if not reference_name or not kraken_dir:
        return None
    report = os.path.join(kraken_dir, f"{reference_name}.ref_kraken2.report")
    output = os.path.join(kraken_dir, f"{reference_name}.ref_kraken2.out")
    if not (os.path.isfile(report) and os.path.isfile(output)):
        return None

    # Hiérarchie du rapport : l'indentation du nom (2 espaces par niveau)
    # donne la profondeur, une pile donne le parent de chaque taxon.
    taxa  = {}   # taxid -> (rang, nom, taxid_parent)
    stack = []   # [(profondeur, taxid)]
    with open(report) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            rank, taxid, raw_name = parts[3].strip(), parts[4].strip(), parts[5]
            depth = (len(raw_name) - len(raw_name.lstrip(" "))) // 2
            while stack and stack[-1][0] >= depth:
                stack.pop()
            parent = stack[-1][1] if stack else None
            taxa[taxid] = (rank, raw_name.strip(), parent)
            stack.append((depth, taxid))

    def species_of(taxid):
        # Remonte jusqu'au rang espèce (S) ; None si le taxon est au-dessus
        while taxid in taxa:
            rank, name, parent = taxa[taxid]
            if rank == "S":
                return name
            taxid = parent
        return None

    # Sortie par séquence : C/U  id  taxid  longueur  k-mers
    bp_by_name = {}
    with open(output) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4 or parts[0] != "C":
                continue
            taxid = parts[2].strip()
            name  = species_of(taxid) or taxa.get(taxid, (None, None, None))[1]
            if not name:
                continue
            length = sum(int(x) for x in parts[3].split("|") if x.isdigit())
            bp_by_name[name] = bp_by_name.get(name, 0) + length

    if not bp_by_name:
        return None
    return max(bp_by_name, key=bp_by_name.get)


def parse_mlst_reports(mlst_dir):
    """
    Lit les rapports MLST (*.mlst.tsv) et retourne un dict :
    { sample_id: { 'scheme': str, 'st': str, 'alleles': {locus: allele} } }
    Format TSV mlst : FILE  SCHEME  ST  LOCUS1  LOCUS2 ...
    """
    results = {}
    if not mlst_dir or not os.path.isdir(mlst_dir):
        return results

    for tsv_file in glob.glob(os.path.join(mlst_dir, "*.mlst.tsv")):
        sample_id = os.path.basename(tsv_file).replace(".mlst.tsv", "")
        with open(tsv_file) as f:
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) < 3:
                    continue
                scheme  = parts[1]
                st      = parts[2]
                # Allèles : format "locus(allele)" à partir de la colonne 3
                alleles = {}
                for allele_field in parts[3:]:
                    m = re.match(r"(\w+)\((.+)\)", allele_field)
                    if m:
                        alleles[m.group(1)] = m.group(2)
                results[sample_id] = {"scheme": scheme, "st": st, "alleles": alleles}
    return results


def parse_qualimap_reports(qualimap_dir):
    """
    Lit les genome_results.txt de Qualimap et retourne un dict :
    { sample_id: { 'mean_coverage': float, 'pct_30x': float } }
    """
    results = {}
    if not qualimap_dir or not os.path.isdir(qualimap_dir):
        return results

    for qualimap_folder in glob.glob(os.path.join(qualimap_dir, "*_qualimap")):
        genome_results = os.path.join(qualimap_folder, "genome_results.txt")
        if not os.path.isfile(genome_results):
            continue
        # sample_id = dossier sans le suffixe _qualimap
        folder_name = os.path.basename(qualimap_folder)
        sample_id   = folder_name.replace("_qualimap", "")

        mean_cov = None
        pct_30x  = None
        with open(genome_results) as f:
            for line in f:
                # Couverture moyenne
                # Qualimap écrit un séparateur de milliers dès que la
                # profondeur dépasse 1000 : « mean coverageData = 1,234.56X ».
                # Le motif d'origine, [\d.]+, ne correspondait plus et la
                # valeur passait silencieusement à None (constat R5).
                m = re.search(r"mean coverageData = ([\d.,]+)X", line)
                if m:
                    mean_cov = float(m.group(1).replace(",", ""))
                # % génome couvert à >=30X
                m = re.search(r"There is a ([\d.]+)% of reference with a coverageData >= 30X", line)
                if m:
                    pct_30x = float(m.group(1))

        results[sample_id] = {
            "mean_coverage": mean_cov,
            "pct_30x": pct_30x
        }
    return results


def parse_checkm2_reports(checkm2_dir):
    """
    Lit les *_checkm2_quality_report.tsv et retourne un dict :
    { sample_id: { 'completeness': float, 'contamination': float } }
    """
    results = {}
    if not checkm2_dir or not os.path.isdir(checkm2_dir):
        return results

    for tsv_file in glob.glob(os.path.join(checkm2_dir, "*_checkm2_quality_report.tsv")):
        sample_id = os.path.basename(tsv_file).replace("_checkm2_quality_report.tsv", "")
        with open(tsv_file) as f:
            header = f.readline().strip().split("\t")
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) < 2:
                    continue
                row = dict(zip(header, parts))
                try:
                    results[sample_id] = {
                        "completeness":  float(row.get("Completeness",  0)),
                        "contamination": float(row.get("Contamination", 0))
                    }
                except ValueError:
                    pass
    return results


# ─────────────────────────────────────────────────────────────────────────────
# 6. GÉNÉRATION DES TABLEAUX HTML
# ─────────────────────────────────────────────────────────────────────────────

def build_qc_table(samples, qualimap_data, checkm2_data, n_samples, positions=None,
                   reference_name=None):
    """Tableau contrôle qualité avec OK/NOK.

    n_samples : nombre de souches analysées, sans la référence.
    reference_name : la référence n'a pas de QC par construction (ni Qualimap,
                ni QUAST, ni CheckM2 ne tournent dessus). Son N/A est normal et
                n'est pas compté. Pour un échantillon du run, en revanche, un
                QC manquant est une anomalie : il alimente un troisième
                compteur au lieu de disparaître des totaux (constat C7).
    positions : nombre de positions renseignées par souche dans l'alignement
                SNP. Une souche dont l'assemblage est fragmenté en porte moins,
                et toutes ses distances sont calculées sur d'autant moins de
                données (constat M1). La colonne donne la cause par souche de
                ce que la heatmap signale par paire."""
    # Seuils
    COVERAGE_THR    = 95.0   # % de l'ASSEMBLAGE couvert à >=30X (pas du génome
                             # attendu : Qualimap tourne sur les lectures
                             # remappées sur l'assemblage poli — constat R7)
    COMPLETENESS_THR = 99.0  # % complétude CheckM2
    CONTAMINATION_THR = 1.0  # % contamination max CheckM2

    n_ok      = 0
    n_nok     = 0
    n_indispo = 0
    rows      = []

    # Référence du nombre de positions : la souche la mieux représentée dans
    # l'alignement. Une souche nettement en dessous est signalée.
    max_positions = max(positions.values()) if positions else 0

    def cellule_profondeur(sample):
        """Profondeur moyenne : information, sans seuil de conformité."""
        valeur = qualimap_data.get(sample, {}).get("mean_coverage")
        return "<td>N/A</td>" if valeur is None else f"<td>{valeur:.1f}X</td>"

    def cellule_positions(sample):
        if not positions or sample not in positions:
            return "<td>N/A</td>"
        valeur = positions[sample]
        part = valeur / max_positions if max_positions else 1.0
        style = "" if part >= 0.9 else ' style="color:#e67e22;font-weight:600;"'
        return f'<td{style}>{fmt_milliers(valeur)} ({part:.0%})</td>'

    for s in samples:
        qm  = qualimap_data.get(s, {})
        ck  = checkm2_data.get(s, {})

        pct_30x     = qm.get("pct_30x",       None)
        completeness  = ck.get("completeness",  None)
        contamination = ck.get("contamination", None)

        cov_ok   = pct_30x     is not None and pct_30x     >= COVERAGE_THR
        comp_ok  = completeness  is not None and completeness  >= COMPLETENESS_THR
        cont_ok  = contamination is not None and contamination <  CONTAMINATION_THR

        has_data = pct_30x is not None and completeness is not None and contamination is not None
        overall_ok = has_data and cov_ok and comp_ok and cont_ok
        est_reference = reference_name is not None and s == reference_name

        if has_data:
            if overall_ok:
                n_ok += 1
            else:
                n_nok += 1
        elif not est_reference:
            # Échantillon du run sans QC exploitable : compté à part, pour que
            # les trois compteurs totalisent toujours le nombre de souches.
            n_indispo += 1

        def fmt(val, ok, unit="%"):
            if val is None:
                return "<td>N/A</td>"
            color = "" if ok else ' style="color:#e74c3c;font-weight:600;"'
            return f'<td{color}>{val:.1f}{unit}</td>'

        if overall_ok:
            badge = '<span class="badge badge-ok"><span class="dot dot-ok"></span>OK</span>'
        elif has_data:
            badge = '<span class="badge badge-nok"><span class="dot dot-nok"></span>NOK</span>'
        elif est_reference:
            # Absence normale : la référence n'est pas passée par le QC.
            badge = '<span style="color:#95a5a6;font-size:12px;">N/A (référence)</span>'
        else:
            badge = ('<span class="badge badge-indispo">'
                     '<span class="dot dot-indispo"></span>QC indisponible</span>')

        rows.append(f"""
        <tr>
            <td><strong>{esc(s)}</strong></td>
            {cellule_positions(s)}
            {cellule_profondeur(s)}
            {fmt(pct_30x, cov_ok)}
            {fmt(completeness, comp_ok)}
            {fmt(contamination, cont_ok)}
            <td>{badge}</td>
        </tr>""")

    summary = f"""
    <div class="qc-summary">
        <div class="qc-summary-card">
            <div class="qs-label">Souches analysées</div>
            <div class="qs-value total">{n_samples}</div>
        </div>
        <div class="qc-summary-card">
            <div class="qs-label">Conformes</div>
            <div class="qs-value ok">{n_ok}</div>
        </div>
        <div class="qc-summary-card">
            <div class="qs-label">Non conformes</div>
            <div class="qs-value nok">{n_nok}</div>
        </div>
        <div class="qc-summary-card">
            <div class="qs-label">QC indisponible</div>
            <div class="qs-value indispo">{n_indispo}</div>
        </div>
    </div>"""

    table = f"""
    {summary}
    <table>
        <thead>
            <tr>
                <th>Souche</th>
                <th>Positions alignées</th>
                <th>Profondeur moy.</th>
                <th>Assemblage ≥30X</th>
                <th>Complétude</th>
                <th>Contamination</th>
                <th>Statut</th>
            </tr>
        </thead>
        <tbody>
            {"".join(rows)}
        </tbody>
    </table>
    <p class="note">Seuils : ≥95% de l'<strong>assemblage</strong> couvert à ≥30X ·
    complétude ≥99% · contamination &lt;1%.<br>
    Qualimap mesure la couverture des lectures remappées sur l'assemblage poli :
    le dénominateur est l'assemblage obtenu, pas le génome attendu. C'est la
    complétude CheckM2 qui dit quelle part du génome a été reconstruite.</p>"""

    return table


def build_kraken_table(samples, kraken_data, reference_name=None, reference_species=None):
    """Tableau identification taxonomique Kraken2 + Bracken.
    La référence n'a pas de reads : on affiche son espèce, puis N/A."""
    rows = []
    for s in samples:
        if reference_name and s == reference_name:
            ref_name = (
                f'<span class="species-name">{esc(reference_species)}</span>'
                if reference_species else
                '<span style="color:#95a5a6;">N/A</span>'
            )
            rows.append(f"""
        <tr>
            <td><strong>{esc(s)}</strong></td>
            <td>{ref_name}</td>
            <td>N/A</td>
            <td>N/A</td>
            <td>N/A</td>
        </tr>""")
            continue

        species_list = kraken_data.get(s, [])
        if not species_list:
            rows.append(f"""
        <tr>
            <td><strong>{esc(s)}</strong></td>
            <td colspan="4" style="color:#95a5a6;font-style:italic;">Données non disponibles</td>
        </tr>""")
            continue

        dominant      = species_list[0] if len(species_list) > 0 else ("—", 0)
        contaminants  = species_list[1:]  # espèces >1% autres que la dominante

        dom_name = f'<span class="species-name">{esc(dominant[0])}</span>'
        dom_pct  = f'<span class="pct-ok">{dominant[1]:.1f}%</span>'

        if contaminants:
            cont_names = "<br>".join(
                f'<span class="species-warn">{esc(c[0])}</span>' for c in contaminants
            )
            cont_pcts = "<br>".join(
                f'<span class="pct-warn">{c[1]:.1f}%</span>' for c in contaminants
            )
        else:
            cont_names = '<span class="dash">—</span>'
            cont_pcts  = '<span class="dash">—</span>'

        rows.append(f"""
        <tr>
            <td><strong>{esc(s)}</strong></td>
            <td>{dom_name}</td>
            <td>{dom_pct}</td>
            <td>{cont_names}</td>
            <td>{cont_pcts}</td>
        </tr>""")

    return f"""
    <table>
        <thead>
            <tr>
                <th>Souche</th>
                <th>Espèce dominante</th>
                <th>%</th>
                <th>Autres espèces &gt;1%</th>
                <th>%</th>
            </tr>
        </thead>
        <tbody>
            {"".join(rows)}
        </tbody>
    </table>
    <p class="note">Pourcentages Bracken : part des reads attribués au rang espèce après redistribution des reads restés au rang genre par Kraken2.</p>"""


def build_mlst_table(samples, mlst_data):
    """Tableau MLST avec ST et allèles."""
    # Déterminer les loci présents
    all_loci = []
    for s in samples:
        d = mlst_data.get(s, {})
        for locus in d.get("alleles", {}).keys():
            if locus not in all_loci:
                all_loci.append(locus)

    loci_headers = "".join(f"<th>{esc(l)}</th>" for l in all_loci)

    rows = []
    for s in samples:
        d = mlst_data.get(s, {})
        if not d:
            allele_cols = "".join(f'<td class="allele-text">—</td>' for _ in all_loci)
            rows.append(f"""
        <tr>
            <td><strong>{esc(s)}</strong></td>
            <td><span class="scheme-text">—</span></td>
            <td><span style="color:#95a5a6;">N/A</span></td>
            {allele_cols}
        </tr>""")
            continue

        scheme  = d.get("scheme", "—")
        st      = d.get("st", "—")
        alleles = d.get("alleles", {})

        st_badge = f'<span class="st-badge">ST{esc(st)}</span>' if st not in ("—", "-", "") else '<span style="color:#95a5a6;">N/A</span>'
        allele_cols = "".join(
            f'<td class="allele-text">{esc(alleles.get(l, "—"))}</td>'
            for l in all_loci
        )

        rows.append(f"""
        <tr>
            <td><strong>{esc(s)}</strong></td>
            <td><span class="scheme-text">{esc(scheme)}</span></td>
            <td>{st_badge}</td>
            {allele_cols}
        </tr>""")

    return f"""
    <table>
        <thead>
            <tr>
                <th>Souche</th>
                <th>Schéma</th>
                <th>ST</th>
                {loci_headers}
            </tr>
        </thead>
        <tbody>
            {"".join(rows)}
        </tbody>
    </table>"""


# ─────────────────────────────────────────────────────────────────────────────
# 7. ASSEMBLAGE DU RAPPORT HTML
# ─────────────────────────────────────────────────────────────────────────────

def build_report(fasta_path, tree_path, output_path, title,
                 kraken_dir, mlst_dir, qualimap_dir, checkm2_dir,
                 software_versions, reference_name=None, pipeline_version="",
                 min_compared_fraction=0.9, logo_path=LOGO_DEFAUT):

    print(f"[1/8] Lecture du FASTA : {fasta_path}")
    sequences = read_fasta(fasta_path)
    samples   = list(sequences.keys())
    # La souche de référence n'est pas un échantillon du run : exclue du compte.
    #
    # POURQUOI s'arrêter plutôt que continuer : si le nom attendu n'est pas dans
    # l'alignement, la référence est recomptée comme un échantillon du run. Le
    # rapport annonce alors une souche de trop et ses statistiques de distance
    # incluent la référence qu'elles devaient exclure — une erreur invisible à
    # la lecture, dont le seul signe était une ligne dans le log de la tâche.
    # Le cas vient d'une dérivation de nom incohérente entre les modules, pas
    # d'une situation légitime (constat R4).
    if reference_name and reference_name not in samples:
        raise SystemExit(
            f"ERREUR : la référence '{reference_name}' est absente de "
            f"l'alignement {fasta_path}.\n"
            f"Séquences présentes : {', '.join(sorted(samples))}.\n"
            "Le nom attendu vient du fichier passé à --reference_fasta, privé "
            "de son extension. Vérifie que kSNP4 a bien reçu la référence et "
            "qu'il en dérive le même nom."
        )
    n_samples = len([s for s in samples if s != reference_name])
    print(f"      {len(samples)} séquences lues ({n_samples} échantillons"
          f"{' + référence ' + reference_name if reference_name else ''})")

    print(f"[2/8] Calcul des distances SNP pairwise...")
    matrix_raw, compared_raw = compute_snp_distances(sequences)

    print(f"[3/8] Chargement et enracinement au midpoint : {tree_path}")
    tree = load_and_root_tree(tree_path)
    bootstrap_present = has_bootstrap(tree)

    print(f"[4/8] Calcul des coordonnées de l'arbre...")
    nodes, leaves = get_tree_coords(tree)

    print(f"[5/8] Réordonnancement de la matrice selon l'arbre...")
    matrix   = reorder_matrix(matrix_raw, leaves)
    compared = reorder_matrix(compared_raw, leaves)

    print(f"[6/8] Lecture des données QC...")
    kraken_data   = parse_bracken_reports(kraken_dir)
    reference_species = parse_reference_species(kraken_dir, reference_name)
    mlst_data     = parse_mlst_reports(mlst_dir)
    qualimap_data = parse_qualimap_reports(qualimap_dir)
    checkm2_data  = parse_checkm2_reports(checkm2_dir)

    # Statistiques distances : entre échantillons du run uniquement.
    # La référence reste dans l'arbre et la heatmap, mais une souche éloignée
    # fixerait la distance maximale et tirerait la moyenne vers le haut.
    study    = [s for s in matrix.index if s != reference_name]
    stat_mat = matrix.loc[study, study]
    dist_vals = stat_mat.values[np.triu_indices(len(stat_mat), k=1)]
    dist_min  = int(dist_vals.min())  if len(dist_vals) else 0
    dist_max  = int(dist_vals.max())  if len(dist_vals) else 0
    dist_mean = f"{dist_vals.mean():.1f}" if len(dist_vals) else "N/A"

    print(f"[7/8] Génération des figures Plotly...")

    n_leaves       = len(leaves)
    tree_height    = max(500, n_leaves * 38)
    heatmap_size   = max(420, n_leaves * 44)
    max_name_len   = max(len(c.name) for c in leaves)
    right_margin   = max(130, max_name_len * 7)

    # Arbre
    tree_traces = build_tree_traces(tree, nodes, bootstrap=bootstrap_present)
    fig_tree = go.Figure(data=tree_traces)
    fig_tree.update_layout(
        title=dict(text="Arbre phylogénétique — enraciné au midpoint", x=0.5, font=dict(size=15)),
        height=tree_height,
        xaxis=dict(title="Distance évolutive", showgrid=True, gridcolor="#ecf0f1", zeroline=False),
        yaxis=dict(showticklabels=False, showgrid=False, zeroline=False, range=[-0.5, n_leaves - 0.5]),
        plot_bgcolor="white", paper_bgcolor="white",
        margin=dict(l=20, r=right_margin, t=50, b=50),
        hovermode="closest"
    )
    if bootstrap_present:
        fig_tree.add_annotation(
            text="UFBoot : <span style='color:#27ae60'>■</span> ≥95  "
                 "<span style='color:#f39c12'>■</span> ≥80  "
                 "<span style='color:#e74c3c'>■</span> <80",
            xref="paper", yref="paper", x=0.01, y=0.01,
            showarrow=False, font=dict(size=10),
            bgcolor="rgba(255,255,255,0.85)",
            bordercolor="#bdc3c7", borderwidth=1
        )

    # Heatmap
    heatmap_trace, annotations = build_heatmap_trace(matrix, compared, min_compared_fraction)
    fig_heatmap = go.Figure(data=[heatmap_trace])
    fig_heatmap.update_layout(
        title=dict(text="Matrice de distances SNP", x=0.5, font=dict(size=15)),
        height=heatmap_size,
        width=heatmap_size + 120,
        annotations=annotations,
        xaxis=dict(tickangle=45, tickfont=dict(size=10), side="bottom"),
        yaxis=dict(tickfont=dict(size=10), autorange="reversed"),
        plot_bgcolor="white", paper_bgcolor="white",
        margin=dict(l=110, r=80, t=60, b=130)
    )

    # Plotly embarqué dans le HTML (~3 Mo) : le rapport s'affiche sans internet
    tree_html    = fig_tree.to_html(full_html=False, include_plotlyjs=True, div_id="tree_div")
    heatmap_html = fig_heatmap.to_html(full_html=False, include_plotlyjs=False, div_id="heatmap_div")

    # Note sur les dénominateurs : sans elle, l'astérisque des cases marquées
    # serait illisible pour un relecteur qui découvre le rapport.
    marquees, max_compared = flagged_pairs(compared, min_compared_fraction)
    seuil_affiche = fmt_milliers(int(max_compared * min_compared_fraction))
    if marquees:
        paires = ", ".join(
            " / ".join(esc(nom) for nom in sorted(paire))
            for paire in sorted(marquees, key=lambda p: sorted(p))
        )
        heatmap_note = (
            f'<p class="note"><strong>{len(marquees)} paire(s) signalée(s) par un '
            f'astérisque</strong> : comparées sur moins de {seuil_affiche} positions '
            f'({min_compared_fraction:.0%} du maximum observé, '
            f'{fmt_milliers(max_compared)}). Leur nombre de SNPs repose sur moins de '
            f'données que celui des autres paires et ne leur est pas directement '
            f'comparable — {paires}. Le détail par paire est dans l\'infobulle.</p>'
        )
    else:
        heatmap_note = (
            f'<p class="note">Toutes les paires sont comparées sur au moins '
            f'{seuil_affiche} positions ({min_compared_fraction:.0%} du maximum '
            f'observé, {fmt_milliers(max_compared)}). Le nombre de positions de '
            f'chaque paire est dans l\'infobulle.</p>'
        )

    # Tableaux QC
    qc_table     = build_qc_table(samples, qualimap_data, checkm2_data, n_samples,
                                  positions={s: int(compared.loc[s, s]) for s in samples},
                                  reference_name=reference_name)
    kraken_table = build_kraken_table(samples, kraken_data, reference_name, reference_species)
    mlst_table   = build_mlst_table(samples, mlst_data)

    # Footer logiciels
    soft_tags = "".join(
        f'<span class="soft-tag">{name} {version}</span>'
        for name, version in software_versions.items()
    )

    logo_b64 = charger_logo(logo_path)
    analysis_date = date.today().strftime("%d %B %Y")

    print(f"[8/8] Écriture du HTML : {output_path}")

    html = f"""<!DOCTYPE html>
<html lang="fr">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>{title}</title>
    <style>
        * {{ box-sizing: border-box; margin: 0; padding: 0; }}
        body {{
            font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
            background: #f5f6fa;
            color: #2c3e50;
        }}
        header {{
            background: white;
            border-bottom: 1px solid #e8eaf0;
            padding: 1.25rem 2.5rem;
            display: flex;
            align-items: center;
            justify-content: space-between;
        }}
        .header-left {{
            display: flex;
            align-items: center;
            gap: 1.5rem;
        }}
        .logo img {{ height: 56px; width: auto; }}
        .divider {{ width: 1px; height: 52px; background: #e8eaf0; }}
        .header-title h1 {{ font-size: 18px; font-weight: 600; color: #1a252f; }}
        .header-title p {{ font-size: 13px; color: #7f8c8d; margin-top: 3px; }}
        .header-right {{ text-align: right; }}
        .header-right .date {{ font-size: 14px; font-weight: 500; color: #2c3e50; }}
        .header-right .version {{ font-size: 12px; color: #95a5a6; margin-top: 2px; }}
        .container {{ max-width: 1200px; margin: 0 auto; padding: 1.5rem 2.5rem 2rem; }}
        .stats-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
            gap: 12px;
            margin-bottom: 1.5rem;
        }}
        .stat-card {{
            background: white;
            border-radius: 10px;
            padding: 1rem 1.25rem;
            border: 1px solid #e8eaf0;
        }}
        .stat-card .value {{ font-size: 26px; font-weight: 700; color: #2980b9; }}
        .stat-card .value.green {{ color: #27ae60; }}
        .stat-card .value.orange {{ color: #e67e22; }}
        .stat-card .value.red {{ color: #e74c3c; }}
        .stat-card .label {{ font-size: 11px; color: #95a5a6; margin-top: 4px; text-transform: uppercase; letter-spacing: 0.05em; }}
        .section {{
            background: white;
            border-radius: 12px;
            border: 1px solid #e8eaf0;
            margin-bottom: 1.25rem;
            overflow: hidden;
        }}
        .section-header {{
            padding: 0.75rem 1.5rem;
            border-bottom: 1px solid #e8eaf0;
            display: flex;
            align-items: center;
            gap: 8px;
        }}
        .section-header h2 {{
            font-size: 12px;
            font-weight: 600;
            color: #95a5a6;
            text-transform: uppercase;
            letter-spacing: 0.07em;
        }}
        .section-icon {{ width: 16px; height: 16px; color: #95a5a6; }}
        .section-body {{ padding: 1.25rem 1.5rem; }}
        .qc-summary {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(140px, 1fr));
            gap: 12px;
            margin-bottom: 1rem;
        }}
        .qc-summary-card {{ background: #f8f9fa; border-radius: 8px; padding: 0.75rem 1rem; }}
        .qc-summary-card .qs-label {{ font-size: 11px; color: #95a5a6; text-transform: uppercase; letter-spacing: 0.05em; margin-bottom: 4px; }}
        .qc-summary-card .qs-value {{ font-size: 24px; font-weight: 700; }}
        .qs-value.total {{ color: #2c3e50; }}
        .qs-value.ok {{ color: #27ae60; }}
        .qs-value.nok {{ color: #e74c3c; }}
        .qs-value.indispo {{ color: #95a5a6; }}
        table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
        th {{
            text-align: left;
            padding: 8px 14px;
            font-size: 11px;
            font-weight: 600;
            color: #95a5a6;
            text-transform: uppercase;
            letter-spacing: 0.05em;
            border-bottom: 1px solid #e8eaf0;
            background: #fafbfc;
        }}
        td {{ padding: 9px 14px; border-bottom: 1px solid #f0f2f5; color: #2c3e50; }}
        tr:last-child td {{ border-bottom: none; }}
        tr:hover td {{ background: #fafbfc; }}
        .badge {{
            display: inline-flex;
            align-items: center;
            gap: 5px;
            padding: 3px 10px;
            border-radius: 99px;
            font-size: 11px;
            font-weight: 600;
        }}
        .badge-ok {{ background: #eafaf1; color: #1e8449; }}
        .badge-nok {{ background: #fdedec; color: #a93226; }}
        .badge-indispo {{ background: #f4f6f7; color: #5d6d7e; }}
        .dot {{ width: 6px; height: 6px; border-radius: 50%; }}
        .dot-ok {{ background: #27ae60; }}
        .dot-nok {{ background: #e74c3c; }}
        .dot-indispo {{ background: #95a5a6; }}
        .note {{ font-size: 11px; color: #95a5a6; margin-top: 0.75rem; font-style: italic; }}
        .species-name {{ font-style: italic; color: #2c3e50; }}
        .species-warn {{ font-style: italic; color: #e67e22; }}
        .pct-warn {{ color: #e67e22; font-weight: 600; }}
        .pct-ok {{ color: #2c3e50; font-weight: 500; }}
        .dash {{ color: #bdc3c7; }}
        .st-badge {{
            display: inline-block;
            padding: 2px 10px;
            background: #ebf5fb;
            color: #1a5276;
            border-radius: 6px;
            font-size: 12px;
            font-weight: 600;
        }}
        .scheme-text {{ color: #95a5a6; font-size: 12px; }}
        .allele-text {{ font-size: 11px; color: #7f8c8d; font-family: monospace; }}
        .phylo-section {{
            background: white;
            border-radius: 12px;
            border: 1px solid #e8eaf0;
            padding: 1.25rem 1.5rem;
            margin-bottom: 1.25rem;
        }}
        .phylo-section h2 {{
            font-size: 12px;
            font-weight: 600;
            color: #95a5a6;
            text-transform: uppercase;
            letter-spacing: 0.07em;
            margin-bottom: 1rem;
            padding-bottom: 0.75rem;
            border-bottom: 1px solid #e8eaf0;
        }}
        footer {{
            background: white;
            border-top: 1px solid #e8eaf0;
            padding: 1rem 2.5rem;
            display: flex;
            flex-wrap: wrap;
            align-items: center;
            gap: 8px;
        }}
        .footer-label {{ font-size: 11px; color: #95a5a6; margin-right: 4px; }}
        .soft-tag {{
            display: inline-block;
            padding: 2px 9px;
            background: #f8f9fa;
            border: 1px solid #e8eaf0;
            border-radius: 6px;
            font-size: 11px;
            color: #7f8c8d;
        }}
    </style>
</head>
<body>

<header>
    <div class="header-left">
        <div class="logo">
            <img src="data:image/webp;base64,{logo_b64}" alt="Hôpitaux Paris Saint-Joseph Marie-Lannelongue">
        </div>
        <div class="divider"></div>
        <div class="header-title">
            <h1>{esc(title)}</h1>
            <p>Analyse phylogénétique · {n_samples} souches{f" · référence {esc(reference_name)}" if reference_name else ""}</p>
        </div>
    </div>
    <div class="header-right">
        <div class="date">{analysis_date}</div>
        <div class="version">nanopore-snp-phylo{f" v{pipeline_version}" if pipeline_version else ""}</div>
    </div>
</header>

<div class="container">

    <div class="stats-grid">
        <div class="stat-card">
            <div class="value">{n_samples}</div>
            <div class="label">Échantillons</div>
        </div>
        <div class="stat-card">
            <div class="value green">{dist_min}</div>
            <div class="label">Distance minimale (SNPs)</div>
        </div>
        <div class="stat-card">
            <div class="value orange">{dist_mean}</div>
            <div class="label">Distance moyenne (SNPs)</div>
        </div>
        <div class="stat-card">
            <div class="value red">{dist_max}</div>
            <div class="label">Distance maximale (SNPs)</div>
        </div>
    </div>

    <div class="section">
        <div class="section-header">
            <svg class="section-icon" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2">
                <path d="M9 12l2 2 4-4m5.618-4.016A11.955 11.955 0 0112 2.944a11.955 11.955 0 01-8.618 3.04A12.02 12.02 0 003 9c0 5.591 3.824 10.29 9 11.622 5.176-1.332 9-6.03 9-11.622 0-1.042-.133-2.052-.382-3.016z"/>
            </svg>
            <h2>Contrôle qualité des assemblages</h2>
        </div>
        <div class="section-body">
            {qc_table}
        </div>
    </div>

    <div class="section">
        <div class="section-header">
            <svg class="section-icon" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2">
                <path d="M9.663 17h4.673M12 3v1m6.364 1.636l-.707.707M21 12h-1M4 12H3m3.343-5.657l-.707-.707m2.828 9.9a5 5 0 117.072 0l-.548.547A3.374 3.374 0 0014 18.469V19a2 2 0 11-4 0v-.531c0-.895-.356-1.754-.988-2.386l-.548-.547z"/>
            </svg>
            <h2>Identification taxonomique (Kraken2 + Bracken)</h2>
        </div>
        <div class="section-body">
            {kraken_table}
        </div>
    </div>

    <div class="section">
        <div class="section-header">
            <svg class="section-icon" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2">
                <path d="M7 20l4-16m2 16l4-16M6 9h14M4 15h14"/>
            </svg>
            <h2>Typage MLST</h2>
        </div>
        <div class="section-body">
            {mlst_table}
        </div>
    </div>

    <div class="phylo-section">
        <h2>Arbre phylogénétique (IQ-TREE · GTR+G+ASC{" · Ultrafast bootstrap 1000" if bootstrap_present else ""})</h2>
        {tree_html}
    </div>

    <div class="phylo-section">
        <h2>Matrice de distances SNP</h2>
        {heatmap_html}
        {heatmap_note}
    </div>

</div>

<footer>
    <span class="footer-label">Logiciels :</span>
    {soft_tags}
</footer>

</body>
</html>"""

    with open(output_path, "w", encoding="utf-8") as f:
        f.write(html)

    print(f"\n✓ Rapport généré : {output_path}")
    print(f"  {n_samples} samples | SNPs : {dist_min}–{dist_max} (moy. {dist_mean})")


# ─────────────────────────────────────────────────────────────────────────────
# 8. CLI
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Rapport HTML phylogénétique interactif — nanopore-snp-phylo"
    )
    parser.add_argument("--fasta",        required=True,  help="Alignement SNP FASTA")
    parser.add_argument("--tree",         required=True,  help="Arbre IQ-TREE Newick (.treefile)")
    parser.add_argument("--output",       default="report.html", help="Fichier HTML de sortie")
    parser.add_argument("--title",        default="Comparaison génomique des souches bactériennes")
    parser.add_argument("--kraken_dir",   default=None,   help="Dossier rapports Kraken2")
    parser.add_argument("--mlst_dir",     default=None,   help="Dossier rapports MLST")
    parser.add_argument("--qualimap_dir", default=None,   help="Dossier rapports Qualimap")
    parser.add_argument("--checkm2_dir",  default=None,   help="Dossier rapports CheckM2")
    parser.add_argument("--pipeline_version", default="", help="Version du pipeline (manifest.version)")
    parser.add_argument("--logo", default=LOGO_DEFAUT,
                        help="Logo embarqué dans l'en-tête du rapport")
    parser.add_argument("--reference_name", default="",   help="Nom de la souche de référence (exclue du nombre d'échantillons)")
    parser.add_argument("--min_compared_fraction", type=float, default=0.9,
                        help="Seuil de signalement des paires : fraction du nombre maximal "
                             "de positions comparées en dessous de laquelle une paire est "
                             "marquée dans la matrice SNP (défaut : 0.9)")
    # Versions des logiciels (passées par le module Nextflow)
    # Les versions ne sont plus codées en dur ici : elles viennent du bloc
    # params.versions de nextflow.config, qui compose aussi le tag des images
    # Docker. Une version absente ressort en « ? » plutôt que d'afficher une
    # valeur qui n'a peut-être pas tourné (constat R6).
    for outil in ("chopper", "flye", "medaka", "ksnp4", "iqtree", "kraken2",
                  "bracken", "mlst", "checkm2", "quast", "qualimap"):
        parser.add_argument(f"--version_{outil}", default="?")
    args = parser.parse_args()

    software_versions = {
        "Chopper":   args.version_chopper,
        "Flye":      args.version_flye,
        "Medaka":    args.version_medaka,
        "kSNP4":     args.version_ksnp4,
        "IQ-TREE2":  args.version_iqtree,
        "Kraken2":   args.version_kraken2,
        "Bracken":   args.version_bracken,
        "MLST":      args.version_mlst,
        "CheckM2":   args.version_checkm2,
        "QUAST":     args.version_quast,
        "Qualimap":  args.version_qualimap,
    }

    build_report(
        fasta_path   = args.fasta,
        tree_path    = args.tree,
        output_path  = args.output,
        title        = args.title,
        kraken_dir   = args.kraken_dir,
        mlst_dir     = args.mlst_dir,
        qualimap_dir = args.qualimap_dir,
        checkm2_dir  = args.checkm2_dir,
        software_versions = software_versions,
        reference_name    = args.reference_name or None,
        pipeline_version  = args.pipeline_version,
        min_compared_fraction = args.min_compared_fraction,
        logo_path         = args.logo,
    )


if __name__ == "__main__":
    main()
