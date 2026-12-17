#!/usr/bin/env python3
"""
00CDFT_koopmans_v2.py
Descriptores globales de CDFT (aproximación de Koopmans) desde logs de Gaussian 16.

Cambios respecto de la versión original:
  1. Parser robusto: toma HOMO, HOMO-1 y LUMO del MISMO bloque (el último
     análisis de población del archivo); antes podía mezclar el HOMO de la
     geometría final con el LUMO de la geometría inicial.
  2. Lee números pegados (p. ej. "-482.12345-482.12340") en átomos pesados.
  3. Capa abierta (UHF/UKS): HOMO = máx(α, β) ocupado y LUMO = mín(α, β) virtual.
  4. Electrofilicidad corregida: ω = μ²/(2η) con η = I − A = ε_L − ε_H
     (Parr et al. 1999). La versión anterior usaba η/2 y daba 2ω.
  5. Se elimina dual_reactivity_index: siempre valía 1 y el descriptor dual
     real es una función local, f⁽²⁾(r), no un índice global.
  6. Resultados en eV (Gaussian imprime los eigenvalores en Hartree).

Referencias: ver CDFT_referencias.bib
"""
import os
import re
import sys
import pandas as pd

HARTREE_TO_EV = 27.211386245988          # CODATA 2018

# ε_HOMO del tetracianoetileno (TCE) en Hartree.
# DEBE calcularse con el mismo funcional/base que las moléculas (aquí B3LYP-D3/6-31G).
E_HOMO_TCE_HA = -0.34428954              # = -9.3683 eV

NUM = re.compile(r'-?\d+\.\d+')          # separa también números pegados
EIG = re.compile(r'^\s*(Alpha|Beta)\s+(occ|virt)\.\s+eigenvalues\s+--(.*)$')


# ----------------------------------------------------------------------
# Lectura del log
# ----------------------------------------------------------------------
def extract_frontier(file_path):
    """
    Devuelve (E_HOMO, E_HOMO-1, E_LUMO, open_shell) en Hartree, tomados del
    ÚLTIMO bloque de eigenvalores del archivo. Un bloque nuevo empieza cada vez
    que aparece 'Alpha occ.' después de una línea de otro tipo.
    """
    blocks, cur, prev = [], None, None
    with open(file_path, 'r', errors='replace') as fh:
        for line in fh:
            m = EIG.match(line)
            if not m:
                prev = None
                continue
            spin, kind, rest = m.groups()
            key = (spin, kind)
            if key == ('Alpha', 'occ') and prev != key:
                cur = {k: [] for k in [('Alpha', 'occ'), ('Alpha', 'virt'),
                                       ('Beta', 'occ'), ('Beta', 'virt')]}
                blocks.append(cur)
            if cur is not None:
                cur[key].extend(float(x) for x in NUM.findall(rest))
            prev = key

    if not blocks:
        return None, None, None, False

    b = blocks[-1]
    occ = b[('Alpha', 'occ')] + b[('Beta', 'occ')]
    virt = b[('Alpha', 'virt')] + b[('Beta', 'virt')]
    open_shell = bool(b[('Beta', 'occ')] or b[('Beta', 'virt')])
    if len(occ) < 2 or not virt:
        return None, None, None, open_shell

    occ_sorted = sorted(occ, reverse=True)
    homo, homo_1 = occ_sorted[0], occ_sorted[1]
    if open_shell:
        # en capa abierta α y β pueden estar degenerados; HOMO-1 = siguiente nivel distinto
        distinct = sorted(set(occ), reverse=True)
        homo_1 = distinct[1] if len(distinct) > 1 else homo
    lumo = min(virt)
    return homo, homo_1, lumo, open_shell


# ----------------------------------------------------------------------
# Descriptores (entradas en eV)                     Referencia original
# ----------------------------------------------------------------------
def gap(H, L):                     return L - H                       # Fukui 1952
def ionization_potential(H):       return -H                          # Koopmans 1934
def electron_affinity(L):          return -L                          # Koopmans 1934
def chemical_potential(H, L):      return (H + L) / 2                 # Parr 1978
def electronegativity(H, L):       return -(H + L) / 2                # Mulliken 1934
def hardness(H, L):                return (L - H) / 2                 # Parr & Pearson 1983
def softness(H, L):                return 1 / (L - H)                 # Yang & Parr 1985, S = 1/(2η)

def electrophilicity(H, L):                                           # Parr 1999
    mu = chemical_potential(H, L)
    return mu**2 / (2 * (L - H))      # η = I − A  →  ω = (H+L)² / [8(L−H)]

def nucleophilicity(H, H_TCE):     return H - H_TCE                   # Domingo 2008
def mu_plus(H, L):                 return (3 * L + H) / 4             # Gázquez 2007
def mu_minus(H, L):                return (L + 3 * H) / 4             # Gázquez 2007
def electroaccepting(H, L):        return (H + 3 * L)**2 / (16 * (L - H))   # ω+, Gázquez 2007
def electrodonating(H, L):         return (3 * H + L)**2 / (16 * (L - H))   # ω−, Gázquez 2007
def net_electrophilicity(H, L):    return electroaccepting(H, L) + electrodonating(H, L)  # Chattaraj 2009
def hyperhardness(H, L, H1):       return L - 2 * H + H1              # Fuentealba & Parr 1991; Morell 2013


def descriptors(H, H1, L, H_TCE):
    return {
        'E_HOMO':                 H,
        'E_HOMO-1':               H1,
        'E_LUMO':                 L,
        'gap':                    gap(H, L),
        'ionization_potential':   ionization_potential(H),
        'electron_affinity':      electron_affinity(L),
        'chemical_potential':     chemical_potential(H, L),
        'electronegativity':      electronegativity(H, L),
        'hardness':               hardness(H, L),
        'softness':               softness(H, L),          # eV^-1
        'electrophilicity':       electrophilicity(H, L),
        'nucleophilicity':        nucleophilicity(H, H_TCE),
        'mu_plus':                mu_plus(H, L),
        'mu_minus':               mu_minus(H, L),
        'electroaccepting_w+':    electroaccepting(H, L),
        'electrodonating_w-':     electrodonating(H, L),
        'net_electrophilicity':   net_electrophilicity(H, L),
        'hyperhardness':          hyperhardness(H, L, H1),
    }


def main():
    directory = sys.argv[1] if len(sys.argv) > 1 else '.'
    output_csv = '00koopmans.csv'
    H_TCE = E_HOMO_TCE_HA * HARTREE_TO_EV

    rows = []
    for fn in sorted(os.listdir(directory)):
        if not fn.endswith('.log'):
            continue
        H, H1, L, open_shell = extract_frontier(os.path.join(directory, fn))
        if H is None:
            print(f'[aviso] {fn}: no se encontraron eigenvalores; se omite.')
            continue
        H, H1, L = (x * HARTREE_TO_EV for x in (H, H1, L))
        row = {'file': fn, 'open_shell': open_shell}
        row.update(descriptors(H, H1, L, H_TCE))
        rows.append(row)
        if open_shell:
            print(f'[aviso] {fn}: capa abierta; HOMO/LUMO tomados de α y β.')

    df = pd.DataFrame(rows).round(6)
    pd.set_option('display.width', 200)
    print(df)
    df.to_csv(output_csv, index=False)
    print(f'Resultados (eV) guardados en {output_csv}')


if __name__ == '__main__':
    main()
