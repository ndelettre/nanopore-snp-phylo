#!/usr/bin/env python3
"""
check_schema_defaults.py — Le schéma EPI2ME doit annoncer les vraies valeurs.
================================================================================
    POURQUOI ce contrôle : nextflow_schema.json est ce qu'EPI2ME Desktop
    affiche à l'opérateur, et ce qu'un relecteur consulte sans lancer le
    pipeline. Rien dans Nextflow ne vérifie qu'il correspond à la
    configuration : les deux documents peuvent diverger sans bruit, et le
    schéma a déjà annoncé des valeurs par défaut absentes (constat R11).

    Le script compare chaque `default` du schéma à la valeur que rend
    réellement `nextflow config`, et signale aussi les paramètres présents
    d'un seul côté.

Usage :
    python3 tests/check_schema_defaults.py [--nextflow chemin/vers/nextflow]
"""

import argparse
import json
import pathlib
import re
import subprocess
import sys

RACINE = pathlib.Path(__file__).resolve().parents[1]


def defauts_du_schema(chemin):
    schema = json.loads(chemin.read_text())
    defauts = {}
    for section in schema["definitions"].values():
        for nom, propriete in section["properties"].items():
            if "default" in propriete:
                defauts[nom] = propriete["default"]
    return defauts


def params_de_la_config(nextflow):
    sortie = subprocess.run(
        [nextflow, "config", "-flat", "."],
        cwd=RACINE, capture_output=True, text=True, check=True,
    ).stdout
    params = {}
    for ligne in sortie.splitlines():
        trouve = re.match(r"params\.(\w+) = (.*)", ligne)
        if not trouve:
            continue
        brut = trouve.group(2).strip()
        if brut.startswith("'") and brut.endswith("'"):
            valeur = brut[1:-1]
        else:
            valeur = {"true": True, "false": False, "null": None}.get(brut, brut)
        params[trouve.group(1)] = valeur
    return params


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--nextflow", default="nextflow")
    args = parser.parse_args()

    defauts = defauts_du_schema(RACINE / "nextflow_schema.json")
    params = params_de_la_config(args.nextflow)

    ecarts = []
    for nom, attendu in sorted(defauts.items()):
        if nom not in params:
            ecarts.append(f"{nom} : déclaré dans le schéma, absent de la configuration")
        elif str(attendu) != str(params[nom]):
            ecarts.append(f"{nom} : schéma={attendu!r} mais configuration={params[nom]!r}")

    # Un paramètre absent du schéma n'apparaît pas dans EPI2ME : l'opérateur ne
    # peut pas le régler. On le signale, sauf pour ceux qui n'ont délibérément
    # pas à y figurer :
    #   - outdir et resultsdir sont imposés par EPI2ME lui-même ;
    #   - versions est une déclaration technique (tags des images Docker et
    #     pied de page du rapport), pas un réglage d'analyse.
    hors_schema = {"outdir", "resultsdir", "versions"}
    for nom in sorted(params):
        if nom not in defauts and params[nom] is not None and nom not in hors_schema:
            ecarts.append(f"{nom} : a une valeur dans la configuration, absent du schéma")

    if ecarts:
        print("Le schéma EPI2ME et la configuration divergent :", file=sys.stderr)
        for ecart in ecarts:
            print(f"  - {ecart}", file=sys.stderr)
        return 1

    print(f"Schéma et configuration concordent sur {len(defauts)} paramètres.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
