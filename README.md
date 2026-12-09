<p align="center"><a href="https://solagene.com/nayancode/tools/"><img src="https://solagene.com/brand/solagene-logo-192.png" width="72" alt="Solagene"></a></p>

# Solagene lab calculators: reference formulas

Reference Python implementations, with tests, of the formulas behind the **free [Solagene lab calculators](https://solagene.com/nayancode/tools/)**. The online calculators run in your browser with nothing uploaded. Use this package when you need the same numbers in a script or notebook, or want to check how a result was calculated.

```python
import labcalc as lc

lc.relative_expression(target_ctrl=26.4, target_treat=23.9, ref_ctrl=18.2, ref_treat=18.0)
# {'ddct': -2.3, 'fold': 4.92..., 'log2': 2.3}

lc.oligo_tm("AGCGGATAACAATTTCACACAGGA", na_mm=50, mg_mm=1.5, primer_nm=250)
lc.solve_dilution(c1=10, v1=None, c2=1, v2=100)   # -> 10.0
```

| Function | Formula | Online calculator |
|---|---|---|
| `relative_expression` | 2^−ΔΔCt (Livak & Schmittgen 2001); Pfaffl ratio when efficiencies differ | [ΔΔCt calculator](https://solagene.com/nayancode/tools/delta-delta-ct-calculator/) |
| `qpcr_standard_curve` | Ct vs log10(quantity); E = 10^(−1/slope) − 1 | [qPCR efficiency](https://solagene.com/nayancode/tools/qpcr-efficiency-calculator/) |
| `oligo_tm` | SantaLucia 1998 nearest-neighbor, Owczarzy 2004 salt correction with free Mg²⁺ | [Primer Tm](https://solagene.com/nayancode/tools/primer-tm-calculator/) |
| `oligo_mw` | Σ NMP masses − 61.96 (5′-OH) | [DNA/RNA molecular weight](https://solagene.com/nayancode/tools/dna-molecular-weight-calculator/) |
| `protein_mw` | Σ average residue masses + H₂O | [Protein molecular weight](https://solagene.com/nayancode/tools/protein-molecular-weight-calculator/) |
| `gc_content` | (G+C)/(G+C+A+T) | [GC content](https://solagene.com/nayancode/tools/gc-content-calculator/) |
| `reverse_complement` | IUPAC-aware | [Reverse complement](https://solagene.com/nayancode/tools/reverse-complement/) |
| `solve_molarity` | mass = M × V × MW | [Molarity](https://solagene.com/nayancode/tools/molarity-calculator/) |
| `solve_dilution` | C1V1 = C2V2 | [Dilution](https://solagene.com/nayancode/tools/dilution-calculator/) |
| `serial_dilution` | stock / factorⁿ | [Serial dilution](https://solagene.com/nayancode/tools/serial-dilution-calculator/) |
| `nucleic_amount` | mol = g / (length × 660); copies = mol × Nₐ | [DNA copy number](https://solagene.com/nayancode/tools/dna-copy-number-calculator/) |
| `pmol_dna` | ng × 1000 / (bp × 650) | [ng to pmol](https://solagene.com/nayancode/tools/ng-to-pmol-converter/) |
| `ligation_insert_ng` | ratio × vector ng × insert length / vector length | [Ligation](https://solagene.com/nayancode/tools/ligation-calculator/) |
| `a260_concentration` | A260 × 50/33/40 × dilution | [DNA concentration](https://solagene.com/nayancode/tools/dna-concentration-calculator/) |
| `protein_conc_a280` | Beer–Lambert, A280 / (ε × l) | [Protein A280](https://solagene.com/nayancode/tools/protein-concentration-a280-calculator/) |
| `rpm_to_rcf` / `rcf_to_rpm` | RCF = 1.118×10⁻⁵ × r × rpm² | [RPM to RCF](https://solagene.com/nayancode/tools/rpm-to-rcf-converter/) |
| `transformation_efficiency` | cfu / µg DNA plated | [Transformation efficiency](https://solagene.com/nayancode/tools/transformation-efficiency-calculator/) |
| `doubling_time` | ln 2 / µ | [Doubling time](https://solagene.com/nayancode/tools/doubling-time-calculator/) |
| `hardy_weinberg` | χ² (1 df) | [Hardy–Weinberg](https://solagene.com/nayancode/tools/hardy-weinberg-calculator/) |

All 50+ calculators, with worked examples and citations: **https://solagene.com/nayancode/tools/**

## Install and test

```bash
pip install git+https://github.com/Solagene/lab-calculators
python -m pytest
```

Pure Python 3.9+, no dependencies.

## Learn the methods

These formulas are taught hands-on in **[Vedicgen courses](https://solagene.com/vedicgen/courses/)**, for example [Real-Time PCR (qPCR) & Gene Expression Analysis](https://solagene.com/vedicgen/courses/qpcr-gene-expression/). Free guides: [ΔΔCt method](https://solagene.com/learn/qpcr-delta-delta-ct-method/), [primer Tm methods](https://solagene.com/learn/primer-tm-calculation-methods/).

## Cite

If you use the calculators in a paper, cite the online tool and the original method papers listed in each docstring. See [CITATION.cff](CITATION.cff).

MIT licensed. © Solagene. Report a problem: contact@solagene.com
