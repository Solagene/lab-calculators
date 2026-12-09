"""Reference implementations of the free Solagene lab calculators (https://solagene.com/nayancode/tools/).

Each function mirrors the formula used by the matching calculator on solagene.com, so results here and on the site
agree. Units are stated in each docstring. Functions return None when inputs are invalid instead of raising.
"""
from __future__ import annotations

import math
import re

__all__ = [
    "gc_content", "reverse_complement", "oligo_mw", "oligo_tm", "protein_mw",
    "solve_molarity", "solve_dilution", "serial_dilution", "nucleic_amount", "pmol_dna",
    "qpcr_standard_curve", "relative_expression", "a260_concentration", "rpm_to_rcf", "rcf_to_rpm",
    "protein_conc_a280", "transformation_efficiency", "doubling_time", "ligation_insert_ng", "hardy_weinberg",
]

AVOGADRO = 6.02214076e23
NUCLEIC_MASS = {"dsDNA": 660.0, "ssDNA": 330.0, "ssRNA": 340.0}  # average g/mol per bp or nt
A260_FACTOR = {"dsDNA": 50.0, "ssDNA": 33.0, "RNA": 40.0}  # ug/mL per A260 unit, 1 cm path

_COMP = {"A": "T", "T": "A", "U": "A", "G": "C", "C": "G", "R": "Y", "Y": "R", "K": "M", "M": "K",
         "S": "S", "W": "W", "B": "V", "V": "B", "D": "H", "H": "D", "N": "N"}


def gc_content(seq: str) -> float:
    """Fraction of G+C among unambiguous bases (S counts as G/C, W as A/T). Calculator: gc-content-calculator."""
    s = seq.upper()
    gc = sum(c in "GCS" for c in s)
    at = sum(c in "ATUW" for c in s)
    return gc / (gc + at) if gc + at else 0.0


def reverse_complement(seq: str, rna: bool = False) -> str:
    """Reverse complement with IUPAC codes; unknown characters become N. Calculator: reverse-complement."""
    out = []
    for c in reversed(seq.upper()):
        x = _COMP.get(c, "N")
        out.append("U" if rna and x == "T" else x)
    return "".join(out)


_NMP = {"A": 313.21, "C": 289.18, "G": 329.21, "T": 304.2, "U": 306.17}


def oligo_mw(seq: str, rna: bool = False) -> float | None:
    """Molecular weight (g/mol) of a single-stranded oligo with 5'-OH: sum of NMP masses - 61.96.
    Calculator: dna-molecular-weight-calculator."""
    total, n = 0.0, 0
    for ch in seq.upper():
        c = "U" if rna and ch == "T" else ch
        if c not in _NMP:
            return None
        total += _NMP[c]
        n += 1
    return total - 61.96 if n else None


# SantaLucia (1998) unified nearest-neighbor parameters: dH (kcal/mol), dS (cal/mol/K)
_NN = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7), "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0), "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4), "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}


def oligo_tm(seq: str, na_mm: float = 50, mg_mm: float = 1.5, dntp_mm: float = 0.2, primer_nm: float = 250) -> float | None:
    """Primer melting temperature (degrees C): SantaLucia 1998 nearest-neighbor with an Owczarzy 2004 salt correction,
    using an effective monovalent concentration that includes free Mg2+ (Mg minus dNTPs). Calculator: primer-tm-calculator."""
    s = seq.upper().replace("U", "T")
    if len(s) < 2 or re.search(r"[^ACGT]", s):
        return None
    dh = ds = 0.0
    for i in range(len(s) - 1):
        h, e = _NN[s[i:i + 2]]
        dh += h
        ds += e
    for end in (s[0], s[-1]):
        if end in "GC":
            dh += 0.1
            ds -= 2.8
        else:
            dh += 2.3
            ds += 4.1
    free_mg = max(0.0, mg_mm - dntp_mm)
    mono = (na_mm + 120 * math.sqrt(free_mg)) / 1000
    f_gc = sum(c in "GC" for c in s) / len(s)
    ct = primer_nm * 1e-9
    tm1m = (dh * 1000) / (ds + 1.987 * math.log(ct / 4)) - 273.15
    inv = 1 / (tm1m + 273.15) + (4.29 * f_gc - 3.95) * 1e-5 * math.log(mono) + 9.4e-6 * math.log(mono) ** 2
    return 1 / inv - 273.15


_AA = {"A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388, "E": 129.1155, "Q": 128.1307,
       "G": 57.0519, "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766,
       "P": 97.1167, "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326}


def protein_mw(seq: str) -> float | None:
    """Average molecular weight (Da) of a protein: sum of residue masses + one water. Calculator:
    protein-molecular-weight-calculator."""
    s = re.sub(r"[^A-Z]", "", seq.upper())
    if not s or any(a not in _AA for a in s):
        return None
    return 18.0153 + sum(_AA[a] for a in s)


def _one_missing(vals):
    return sum(v is None for v in vals) == 1 and all(v is None or (math.isfinite(v) and v > 0) for v in vals)


def solve_molarity(mass=None, molarity=None, volume=None, mw=None):
    """mass (g) = molarity (mol/L) x volume (L) x MW (g/mol); pass exactly one as None. Calculator: molarity-calculator."""
    if not _one_missing([mass, molarity, volume, mw]):
        return None
    if mass is None:
        return molarity * volume * mw
    if molarity is None:
        return mass / (volume * mw)
    if volume is None:
        return mass / (molarity * mw)
    return mass / (molarity * volume)


def solve_dilution(c1=None, v1=None, c2=None, v2=None):
    """C1 x V1 = C2 x V2; pass exactly one as None. Calculator: dilution-calculator."""
    if not _one_missing([c1, v1, c2, v2]):
        return None
    if c1 is None:
        return c2 * v2 / v1
    if v1 is None:
        return c2 * v2 / c1
    if c2 is None:
        return c1 * v1 / v2
    return c1 * v1 / c2


def serial_dilution(stock: float, factor: float, steps: int, final_volume: float):
    """Concentration, transfer and diluent volume per step. Calculator: serial-dilution-calculator."""
    if not (stock > 0 and factor > 1 and final_volume > 0 and isinstance(steps, int) and 1 <= steps <= 24):
        return None
    transfer = final_volume / factor
    return [{"step": i + 1, "conc": stock / factor ** (i + 1), "transfer": transfer, "diluent": final_volume - transfer}
            for i in range(steps)]


def nucleic_amount(mass_ng: float, length: float, kind: str = "dsDNA"):
    """pmol and copies from ng of nucleic acid (length in bp or nt). Calculator: dna-copy-number-calculator."""
    if not (mass_ng > 0 and length > 0) or kind not in NUCLEIC_MASS:
        return None
    mol = mass_ng * 1e-9 / (length * NUCLEIC_MASS[kind])
    return {"pmol": mol * 1e12, "copies": mol * AVOGADRO}


def pmol_dna(ng: float, length_bp: float, bp_mass: float = 650.0) -> float | None:
    """pmol of dsDNA = ng x 1000 / (bp x 650). Calculator: ng-to-pmol-converter."""
    return ng * 1000 / (length_bp * bp_mass) if ng > 0 and length_bp > 0 and bp_mass > 0 else None


def qpcr_standard_curve(quantities, cts):
    """Linear fit of Ct against log10(quantity); efficiency = 10^(-1/slope) - 1. Calculator: qpcr-efficiency-calculator."""
    pts = [(math.log10(q), c) for q, c in zip(quantities, cts) if q > 0 and math.isfinite(c)]
    if len(pts) < 3:
        return None
    n = len(pts)
    mx = sum(x for x, _ in pts) / n
    my = sum(y for _, y in pts) / n
    sxx = sum((x - mx) ** 2 for x, _ in pts)
    if sxx == 0:
        return None
    slope = sum((x - mx) * (y - my) for x, y in pts) / sxx
    intercept = my - slope * mx
    ss_tot = sum((y - my) ** 2 for _, y in pts)
    ss_res = sum((y - (intercept + slope * x)) ** 2 for x, y in pts)
    return {"slope": slope, "intercept": intercept, "r2": 1.0 if ss_tot == 0 else 1 - ss_res / ss_tot,
            "efficiency": 10 ** (-1 / slope) - 1 if slope < 0 else float("nan")}


def relative_expression(target_ctrl, target_treat, ref_ctrl, ref_treat, eff_target=2.0, eff_ref=2.0):
    """Fold change. With both amplification factors = 2 this is 2^-ddCt (Livak); otherwise the Pfaffl ratio.
    Amplification factor = 1 + efficiency (e.g. 1.95 for 95%). Calculator: delta-delta-ct-calculator."""
    d_t = target_ctrl - target_treat
    d_r = ref_ctrl - ref_treat
    ddct = (target_treat - ref_treat) - (target_ctrl - ref_ctrl)
    fold = eff_target ** d_t / eff_ref ** d_r
    return {"ddct": ddct, "fold": fold, "log2": math.log2(fold)}


def a260_concentration(a260: float, kind: str = "dsDNA", dilution: float = 1.0) -> float:
    """Concentration in ng/uL (= ug/mL) from A260, 1 cm path. Calculator: dna-concentration-calculator."""
    return a260 * A260_FACTOR[kind] * dilution


def rpm_to_rcf(rpm: float, radius_cm: float) -> float:
    """RCF (x g) = 1.118e-5 x r(cm) x rpm^2. Calculator: rpm-to-rcf-converter."""
    return 1.118e-5 * radius_cm * rpm * rpm


def rcf_to_rpm(rcf: float, radius_cm: float) -> float:
    return math.sqrt(rcf / (1.118e-5 * radius_cm))


def protein_conc_a280(a280: float, ext_coeff: float, mw: float, path_cm: float = 1.0):
    """Beer-Lambert: molar = A280 / (epsilon x path); mg/mL = molar x MW. Calculator: protein-concentration-a280-calculator."""
    molar = a280 / (ext_coeff * path_cm)
    return {"molar": molar, "mg_per_ml": molar * mw}


def transformation_efficiency(colonies: int, dna_ng: float, total_ul: float, plated_ul: float) -> float | None:
    """Colony-forming units per ug of DNA. Calculator: transformation-efficiency-calculator."""
    if colonies >= 0 and dna_ng > 0 and total_ul > 0 and 0 < plated_ul <= total_ul:
        return colonies / dna_ng * 1000 * (total_ul / plated_ul)
    return None


def doubling_time(n0: float, n: float, time: float):
    """Exponential growth rate, generations and doubling time. Calculator: doubling-time-calculator."""
    if not (n0 > 0 and n > 0 and time > 0):
        return None
    mu = math.log(n / n0) / time
    return {"rate": mu, "generations": math.log2(n / n0), "doubling_time": math.log(2) / mu if mu > 0 else float("nan")}


def ligation_insert_ng(vector_ng: float, vector_len: float, insert_len: float, ratio: float = 3.0) -> float | None:
    """Insert mass for a molar insert:vector ratio = ratio x vector ng x insert length / vector length.
    Calculator: ligation-calculator."""
    if vector_ng > 0 and vector_len > 0 and insert_len > 0 and ratio > 0:
        return ratio * vector_ng * insert_len / vector_len
    return None


def hardy_weinberg(n_aa: int, n_ab: int, n_bb: int):
    """Allele frequencies, expected counts and chi-square (1 df) for Hardy-Weinberg equilibrium.
    Calculator: hardy-weinberg-calculator (which also reports the exact test)."""
    n = n_aa + n_ab + n_bb
    if min(n_aa, n_ab, n_bb) < 0 or n < 2:
        return None
    p = (2 * n_aa + n_ab) / (2 * n)
    q = 1 - p
    if p in (0, 1):
        return None
    exp = (p * p * n, 2 * p * q * n, q * q * n)
    chi2 = sum((o - e) ** 2 / e for o, e in zip((n_aa, n_ab, n_bb), exp))
    return {"p": p, "q": q, "expected": exp, "chi2": chi2, "p_value": math.erfc(math.sqrt(chi2 / 2))}
