"""
test_phylo_report.py — Tests unitaires de bin/phylo_report.py.
================================================================================
    POURQUOI tester ce script en priorité : c'est lui qui produit la pièce
    versée au dossier (distances SNP, statut QC, identification). Une erreur
    y est silencieuse — le rapport s'affiche quand même — alors qu'une erreur
    dans un module Nextflow fait échouer le run bruyamment.

    Ces tests couvrent les fonctions pures : lecture du FASTA, calcul des
    distances, lecture des fichiers QC et génération des tableaux. Le rendu
    Plotly et l'assemblage final du HTML ne sont pas testés ici : ils sont
    couverts par l'exécution de bout en bout du profil `test`.
"""

import pandas as pd
import pytest


# ─────────────────────────────────────────────────────────────────────────────
# Lecture du FASTA
# ─────────────────────────────────────────────────────────────────────────────

def test_read_fasta_sequence_simple(phylo, write):
    path = write("aln.fasta", ">souche_A\nACGT\n>souche_B\nACGA\n")
    assert phylo.read_fasta(str(path)) == {"souche_A": "ACGT", "souche_B": "ACGA"}


def test_read_fasta_concatene_les_lignes(phylo, write):
    """Un FASTA replié sur plusieurs lignes doit donner une seule séquence."""
    path = write("aln.fasta", ">s1\nACGT\nACGT\nAC\n")
    assert phylo.read_fasta(str(path)) == {"s1": "ACGTACGTAC"}


def test_read_fasta_coupe_len_tete_au_premier_blanc(phylo, write):
    """kSNP4 n'ajoute pas de description, mais un FASTA externe le peut."""
    path = write("aln.fasta", ">s1 description ignoree\nACGT\n")
    assert list(phylo.read_fasta(str(path))) == ["s1"]


# ─────────────────────────────────────────────────────────────────────────────
# Distances SNP
# ─────────────────────────────────────────────────────────────────────────────

def test_distances_sequences_identiques(phylo):
    mat, _ = phylo.compute_snp_distances({"a": "ACGT", "b": "ACGT"})
    assert mat.loc["a", "b"] == 0


def test_distances_compte_les_differences(phylo):
    mat, _ = phylo.compute_snp_distances({"a": "ACGT", "b": "AGGA"})
    assert mat.loc["a", "b"] == 2


def test_distances_matrice_symetrique_et_diagonale_nulle(phylo):
    mat, _ = phylo.compute_snp_distances({"a": "ACGT", "b": "AGGA", "c": "TTTT"})
    for x in mat.index:
        assert mat.loc[x, x] == 0
        for y in mat.columns:
            assert mat.loc[x, y] == mat.loc[y, x]


@pytest.mark.parametrize("manquant", ["N", "-"])
def test_distances_ignorent_les_positions_manquantes(phylo, manquant):
    """
    Une position où l'un des deux génomes n'a pas de base ne peut pas être
    comparée : elle ne doit compter ni comme identique, ni comme différente.
    """
    mat, _ = phylo.compute_snp_distances({"a": f"AC{manquant}T", "b": "ACGA"})
    assert mat.loc["a", "b"] == 1    # seule la 4e position diffère


def test_distances_insensibles_a_la_casse(phylo):
    mat, _ = phylo.compute_snp_distances({"a": "acgt", "b": "ACGA"})
    assert mat.loc["a", "b"] == 1


# ─────────────────────────────────────────────────────────────────────────────
# M1 — dénominateur des distances
# ─────────────────────────────────────────────────────────────────────────────

def test_positions_comparees_comptees_par_paire(phylo):
    """Une position manquante chez l'un réduit le dénominateur de la paire."""
    _, compared = phylo.compute_snp_distances({"a": "ACNT", "b": "ACGA"})
    assert compared.loc["a", "b"] == 3      # la 3e position n'est pas comparable


def test_positions_comparees_diagonale(phylo):
    """
    La diagonale donne le nombre de positions renseignées de chaque souche :
    un 0 y serait trompeur dans l'infobulle.
    """
    _, compared = phylo.compute_snp_distances({"a": "AC--T", "b": "ACGGT"})
    assert compared.loc["a", "a"] == 3
    assert compared.loc["b", "b"] == 5


def test_meme_nombre_de_snps_denominateurs_differents(phylo):
    """
    Le cas qui motive M1 : deux paires affichent le même nombre de SNPs sans
    reposer sur la même quantité de données.
    """
    sequences = {
        "complete_1": "ACGTACGTAC",
        "complete_2": "ACGTACGTAG",          # 1 SNP sur 10 positions
        "fragmentee": "ACGTA-----",          # moitié absente
        "fragmentee_2": "ACGTG-----",        # 1 SNP sur 5 positions
    }
    mat, compared = phylo.compute_snp_distances(sequences)
    assert mat.loc["complete_1", "complete_2"] == 1
    assert mat.loc["fragmentee", "fragmentee_2"] == 1
    # Même distance affichée, dénominateurs incomparables
    assert compared.loc["complete_1", "complete_2"] == 10
    assert compared.loc["fragmentee", "fragmentee_2"] == 5


def test_flagged_pairs_signale_sous_le_seuil(phylo):
    _, compared = phylo.compute_snp_distances({
        "a": "ACGTACGTAC",
        "b": "ACGTACGTAG",
        "c": "ACGTA-----",
    })
    marquees, maximum = phylo.flagged_pairs(compared, min_fraction=0.9)
    assert maximum == 10
    assert frozenset(("a", "b")) not in marquees      # 10 positions
    assert frozenset(("a", "c")) in marquees          # 5 positions


def test_flagged_pairs_seuil_permissif_ne_signale_rien(phylo):
    _, compared = phylo.compute_snp_distances({"a": "ACGT", "b": "ACGA"})
    marquees, _ = phylo.flagged_pairs(compared, min_fraction=0.9)
    assert marquees == set()


def test_heatmap_expose_le_denominateur_dans_linfobulle(phylo):
    mat, compared = phylo.compute_snp_distances({"a": "ACGT", "b": "ACGA"})
    trace, _ = phylo.build_heatmap_trace(mat, compared, min_fraction=0.9)
    assert "positions comparées" in trace.hovertemplate
    assert trace.customdata is not None


def test_heatmap_marque_les_paires_signalees(phylo):
    mat, compared = phylo.compute_snp_distances({
        "a": "ACGTACGTAC",
        "b": "ACGTACGTAG",
        "c": "ACGTG-----",
    })
    _, annotations = phylo.build_heatmap_trace(mat, compared, min_fraction=0.9)
    marquees = [a for a in annotations if a["text"].endswith("*")]
    assert marquees, "les paires sous le seuil doivent porter un astérisque"
    # a/b est comparée sur tout l'alignement : jamais marquée
    ab = [a for a in annotations if {a["x"], a["y"]} == {"a", "b"}]
    assert all(not a["text"].endswith("*") for a in ab)


def test_qc_table_affiche_les_positions_alignees(phylo):
    html = phylo.build_qc_table(
        ["bc01"], {"bc01": CONFORME}, {"bc01": CONFORME_CK}, n_samples=1,
        positions={"bc01": 1500})
    assert "<th>Positions alignées</th>" in html
    assert "1\u202f500" in html          # séparateur de milliers français


# ─────────────────────────────────────────────────────────────────────────────
# R10 — échappement HTML
# ─────────────────────────────────────────────────────────────────────────────

HOSTILE = "bc<b>01</b> & Cie"


def test_esc_echappe_chevrons_et_esperluette(phylo):
    echappe = phylo.esc(HOSTILE)
    assert "<b>" not in echappe
    assert "&lt;b&gt;" in echappe and "&amp;" in echappe


def test_qc_table_echappe_le_nom_de_souche(phylo):
    html = phylo.build_qc_table([HOSTILE], {HOSTILE: CONFORME},
                                {HOSTILE: CONFORME_CK}, n_samples=1)
    assert "<b>01</b>" not in html
    assert "&lt;b&gt;" in html


def test_kraken_table_echappe_nom_et_espece(phylo):
    html = phylo.build_kraken_table(
        [HOSTILE], {HOSTILE: [("Escherichia <i>coli</i> & al.", 98.0)]})
    assert "<i>coli</i>" not in html
    assert "&lt;i&gt;" in html


def test_mlst_table_echappe_schema_st_et_alleles(phylo):
    html = phylo.build_mlst_table(
        [HOSTILE],
        {HOSTILE: {"scheme": "cdiff<x>", "st": "11<y>",
                   "alleles": {"adk<z>": "1<w>"}}})
    for brut in ("<x>", "<y>", "<z>", "<w>"):
        assert brut not in html
    assert "&lt;x&gt;" in html


# ─────────────────────────────────────────────────────────────────────────────
# R4 — référence absente de l'alignement
# ─────────────────────────────────────────────────────────────────────────────

def _rapport_minimal(phylo, tmp_path, reference_name):
    """Appelle build_report sur un alignement à trois séquences."""
    aln = tmp_path / "aln.fasta"
    aln.write_text(">s1\nACGT\n>s2\nACGA\n>s3\nACGC\n")
    arbre = tmp_path / "t.nwk"
    arbre.write_text("(s1:0.1,(s2:0.1,s3:0.1):0.1);\n")
    return phylo.build_report(
        fasta_path=str(aln), tree_path=str(arbre),
        output_path=str(tmp_path / "r.html"), title="test",
        kraken_dir=str(tmp_path), mlst_dir=str(tmp_path),
        qualimap_dir=str(tmp_path), checkm2_dir=str(tmp_path),
        software_versions={}, reference_name=reference_name)


def test_reference_absente_de_lalignement_arrete_le_rapport(phylo, tmp_path):
    """
    Sans arrêt, la référence est recomptée comme un échantillon du run : le
    rapport annonce une souche de trop et ses statistiques de distance
    incluent la référence qu'elles devaient exclure.
    """
    with pytest.raises(SystemExit) as echec:
        _rapport_minimal(phylo, tmp_path, "souche_absente")
    message = str(echec.value)
    assert "souche_absente" in message          # le nom attendu
    assert "s1" in message and "s3" in message  # les noms présents
    assert not (tmp_path / "r.html").exists()


def test_reference_presente_ne_bloque_pas(phylo, tmp_path):
    _rapport_minimal(phylo, tmp_path, "s3")
    assert (tmp_path / "r.html").exists()


def test_sans_reference_le_rapport_est_produit(phylo, tmp_path):
    _rapport_minimal(phylo, tmp_path, None)
    assert (tmp_path / "r.html").exists()


# ─────────────────────────────────────────────────────────────────────────────
# C7 — QC manquant
# ─────────────────────────────────────────────────────────────────────────────

def compteurs(html):
    """Les trois compteurs du bandeau QC, dans l'ordre OK / NOK / indisponible."""
    import re
    return [int(v) for v in re.findall(
        r'<div class="qs-value (?:ok|nok|indispo)">(\d+)</div>', html)]


def test_qc_table_les_trois_compteurs_totalisent_les_souches(phylo):
    """
    Un échantillon dont CheckM2 n'a rien produit ne doit pas disparaître des
    totaux : sinon « Conformes » + « Non conformes » ne fait plus le compte,
    sans que rien ne le signale.
    """
    html = phylo.build_qc_table(
        ["bc01", "bc02", "bc03"],
        {"bc01": CONFORME, "bc02": {"pct_30x": 10.0}, "bc03": CONFORME},
        {"bc01": CONFORME_CK, "bc02": CONFORME_CK},      # bc03 sans CheckM2
        n_samples=3)
    assert compteurs(html) == [1, 1, 1]
    assert sum(compteurs(html)) == 3
    assert "QC indisponible" in html


def test_qc_table_la_reference_nest_pas_comptee_comme_indisponible(phylo):
    """La référence n'a pas de QC par construction : son N/A est normal."""
    html = phylo.build_qc_table(
        ["bc01", "REF"],
        {"bc01": CONFORME}, {"bc01": CONFORME_CK},
        n_samples=1, reference_name="REF")
    assert compteurs(html) == [1, 0, 0]
    assert "N/A (référence)" in html
    assert "QC indisponible" not in html.split("REF")[-1]


def test_qc_table_distingue_reference_et_echantillon_sans_qc(phylo):
    """Les deux cas coexistent et restent distincts."""
    html = phylo.build_qc_table(
        ["bc01", "bc02", "REF"],
        {"bc01": CONFORME}, {"bc01": CONFORME_CK},
        n_samples=2, reference_name="REF")
    assert compteurs(html) == [1, 0, 1]        # bc02 indisponible, REF ignorée
    assert "N/A (référence)" in html
    assert "QC indisponible" in html


def test_qc_table_sans_positions_reste_fonctionnel(phylo):
    """La colonne ne doit pas casser un appel qui ne fournit pas le décompte."""
    html = phylo.build_qc_table(["bc01"], {"bc01": CONFORME},
                                {"bc01": CONFORME_CK}, n_samples=1)
    assert "N/A" in html


# ─────────────────────────────────────────────────────────────────────────────
# Réordonnancement selon l'arbre
# ─────────────────────────────────────────────────────────────────────────────

def test_reorder_matrix_suit_lordre_des_feuilles(phylo):
    class Feuille:
        def __init__(self, name):
            self.name = name

    mat = pd.DataFrame(0, index=["a", "b", "c"], columns=["a", "b", "c"])
    reordonnee = phylo.reorder_matrix(mat, [Feuille("c"), Feuille("a"), Feuille("b")])
    assert list(reordonnee.index) == ["c", "a", "b"]


# ─────────────────────────────────────────────────────────────────────────────
# Lecture des fichiers QC
# ─────────────────────────────────────────────────────────────────────────────

BRACKEN_ENTETE = ("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads"
                  "\tadded_reads\tnew_est_reads\tfraction_total_reads\n")


def test_bracken_trie_et_filtre_a_1_pourcent(phylo, write, tmp_path):
    write("bc01.bracken.tsv", BRACKEN_ENTETE
          + "Escherichia coli\t562\tS\t200\t50\t250\t0.028\n"
          + "Clostridioides difficile\t1496\tS\t4500\t4000\t8500\t0.970\n"
          + "Bacillus subtilis\t1423\tS\t10\t0\t10\t0.002\n")
    resultat = phylo.parse_bracken_reports(str(tmp_path))
    # Trié par pourcentage décroissant, l'espèce sous 1% est écartée
    especes = [nom for nom, _ in resultat["bc01"]]
    assert especes == ["Clostridioides difficile", "Escherichia coli"]
    assert [pct for _, pct in resultat["bc01"]] == pytest.approx([97.0, 2.8])


def test_bracken_dossier_absent_rend_un_dict_vide(phylo):
    assert phylo.parse_bracken_reports("/dossier/qui/nexiste/pas") == {}


def test_mlst_lit_schema_st_et_alleles(phylo, write, tmp_path):
    write("bc01.mlst.tsv", "bc01.fasta\tcdifficile\t11\tadk(1)\ttpi(3)\n")
    resultat = phylo.parse_mlst_reports(str(tmp_path))
    assert resultat["bc01"]["scheme"] == "cdifficile"
    assert resultat["bc01"]["st"] == "11"
    assert resultat["bc01"]["alleles"] == {"adk": "1", "tpi": "3"}


def test_qualimap_lit_couverture_et_pourcentage(phylo, tmp_path):
    dossier = tmp_path / "bc01_qualimap"
    dossier.mkdir()
    (dossier / "genome_results.txt").write_text(
        "     mean coverageData = 85.42X\n"
        "     There is a 99.1% of reference with a coverageData >= 30X\n")
    resultat = phylo.parse_qualimap_reports(str(tmp_path))
    assert resultat["bc01"]["mean_coverage"] == 85.42
    assert resultat["bc01"]["pct_30x"] == 99.1


def test_qualimap_tolere_le_separateur_de_milliers(phylo, tmp_path):
    """
    Qualimap écrit « 1,234.56X » dès que la profondeur dépasse 1000. Le motif
    d'origine n'y correspondait pas et la valeur passait à None sans bruit.
    """
    dossier = tmp_path / "bc01_qualimap"
    dossier.mkdir()
    (dossier / "genome_results.txt").write_text(
        "     mean coverageData = 1,234.56X\n"
        "     There is a 99.1% of reference with a coverageData >= 30X\n")
    resultat = phylo.parse_qualimap_reports(str(tmp_path))
    assert resultat["bc01"]["mean_coverage"] == 1234.56


def test_qc_table_affiche_la_profondeur_moyenne(phylo):
    """La profondeur était lue mais n'apparaissait nulle part."""
    html = phylo.build_qc_table(
        ["bc01"], {"bc01": {"pct_30x": 99.0, "mean_coverage": 85.4}},
        {"bc01": CONFORME_CK}, n_samples=1)
    assert "<th>Profondeur moy.</th>" in html
    assert "85.4X" in html


def test_checkm2_lit_completude_et_contamination(phylo, write, tmp_path):
    write("bc01_checkm2_quality_report.tsv",
          "Name\tCompleteness\tContamination\nbc01\t99.5\t0.4\n")
    resultat = phylo.parse_checkm2_reports(str(tmp_path))
    assert resultat["bc01"] == {"completeness": 99.5, "contamination": 0.4}


def test_reference_species_retient_lespece_qui_couvre_le_plus_de_bases(phylo, write, tmp_path):
    """
    Un plasmide classé dans une autre espèce ne doit pas l'emporter sur le
    chromosome, qui représente l'essentiel des paires de bases.
    """
    write("REF.ref_kraken2.report",
          "100\t1000\t0\tR\t1\troot\n"
          "100\t1000\t0\tD\t2\t  Bacteria\n"
          "90\t900\t10\tG\t1870884\t    Clostridioides\n"
          "80\t800\t5\tS\t1496\t      Clostridioides difficile\n"
          "70\t700\t700\tS1\t645462\t        Clostridioides difficile 630\n"
          "10\t100\t0\tG\t561\t    Escherichia\n"
          "10\t100\t100\tS\t562\t      Escherichia coli\n")
    write("REF.ref_kraken2.out",
          "C\tchromosome\t645462\t4200000\tx\n"      # sous-espèce → remonte à S
          "C\tplasmide1\t562\t80000\tx\n"
          "U\tnon_classe\t0\t5000\tx\n")
    assert phylo.parse_reference_species(str(tmp_path), "REF") == "Clostridioides difficile"


def test_reference_species_sans_fichier_rend_none(phylo, tmp_path):
    assert phylo.parse_reference_species(str(tmp_path), "ABSENTE") is None


# ─────────────────────────────────────────────────────────────────────────────
# Tableaux HTML
# ─────────────────────────────────────────────────────────────────────────────

CONFORME = {"pct_30x": 99.0}
CONFORME_CK = {"completeness": 99.9, "contamination": 0.1}


def test_qc_table_compte_conformes_et_non_conformes(phylo):
    qualimap = {"bc01": CONFORME, "bc02": {"pct_30x": 50.0}}
    checkm2 = {"bc01": CONFORME_CK, "bc02": CONFORME_CK}
    html = phylo.build_qc_table(["bc01", "bc02"], qualimap, checkm2, n_samples=2)
    assert '<div class="qs-value ok">1</div>' in html
    assert '<div class="qs-value nok">1</div>' in html


def test_qc_table_affiche_le_nombre_de_souches_fourni(phylo):
    """n_samples exclut la référence : il ne se déduit pas de len(samples)."""
    html = phylo.build_qc_table(["bc01", "REF"], {"bc01": CONFORME},
                                {"bc01": CONFORME_CK}, n_samples=1)
    assert '<div class="qs-value total">1</div>' in html


def test_kraken_table_marque_la_reference_en_na(phylo):
    html = phylo.build_kraken_table(
        ["bc01", "REF"],
        {"bc01": [("Clostridioides difficile", 98.0)]},
        reference_name="REF",
        reference_species="Clostridioides difficile")
    ligne_ref = [l for l in html.splitlines() if "REF" in l]
    assert ligne_ref, "la référence doit apparaître dans le tableau"
    assert html.count("N/A") >= 3      # %, autres espèces, % des autres


def test_mlst_table_liste_tous_les_loci_rencontres(phylo):
    mlst = {"bc01": {"scheme": "cdifficile", "st": "11",
                     "alleles": {"adk": "1", "tpi": "3"}},
            "bc02": {"scheme": "cdifficile", "st": "37",
                     "alleles": {"adk": "2", "recA": "5"}}}
    html = phylo.build_mlst_table(["bc01", "bc02"], mlst)
    for locus in ("adk", "tpi", "recA"):
        assert f"<th>{locus}</th>" in html
