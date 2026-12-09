import math

import labcalc as lc


def close(a, b, tol=1e-6):
    return abs(a - b) <= tol * max(1.0, abs(b))


def test_gc_and_revcomp():
    assert lc.gc_content("ATGC") == 0.5
    assert lc.reverse_complement("ATGC") == "GCAT"
    assert lc.reverse_complement("AUGC", rna=True) == "GCAU"
    assert lc.reverse_complement("RYN") == "NRY"


def test_oligo_mw():
    # 313.21 + 304.2 + 329.21 + 289.18 - 61.96
    assert close(lc.oligo_mw("ATGC"), 1173.84)
    assert lc.oligo_mw("ATGX") is None


def test_oligo_tm_is_reasonable():
    tm = lc.oligo_tm("AGCGGATAACAATTTCACACAGGA")  # M13 reverse primer, 24 nt
    assert 55 < tm < 70
    assert lc.oligo_tm("AGCGGATAACAATTTCACACAGGA", mg_mm=3) > tm  # more Mg2+ stabilizes
    assert lc.oligo_tm("ACGN") is None


def test_protein_mw():
    # Gly-Gly: 2 x 57.0519 + 18.0153
    assert close(lc.protein_mw("GG"), 132.1191)


def test_molarity_and_dilution():
    assert close(lc.solve_molarity(molarity=1, volume=0.1, mw=58.44), 5.844)
    assert close(lc.solve_dilution(c1=10, v1=None, c2=1, v2=100), 10)
    assert lc.solve_dilution(c1=10, v1=None, c2=None, v2=100) is None


def test_qpcr_standard_curve_100_percent():
    q = [1e5, 1e4, 1e3, 1e2]
    ct = [15 + 3.3219 * i for i in range(4)]
    fit = lc.qpcr_standard_curve(q, ct)
    assert close(fit["efficiency"], 1.0, 1e-3)
    assert close(fit["r2"], 1.0)


def test_livak_example():
    r = lc.relative_expression(target_ctrl=26.4, target_treat=23.9, ref_ctrl=18.2, ref_treat=18.0)
    assert close(r["ddct"], -2.3)
    assert close(r["fold"], 2 ** 2.3)


def test_misc():
    assert close(lc.rpm_to_rcf(10000, 10), 11180)
    assert close(lc.a260_concentration(0.5, "dsDNA"), 25)
    assert close(lc.pmol_dna(650, 1000), 1.0)
    assert close(lc.ligation_insert_ng(50, 3000, 1000, 3), 50)
    hw = lc.hardy_weinberg(25, 50, 25)
    assert close(hw["chi2"], 0.0) and close(hw["p_value"], 1.0)
    assert math.isclose(lc.doubling_time(1, 8, 3)["doubling_time"], 1.0)
