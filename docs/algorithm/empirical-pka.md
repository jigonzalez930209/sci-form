# Empirical pKa sites

`compute_empirical_pka` is a fast 2D screen for acidic and basic sites. It does
not solve the electronic structure and it does not replace the thermodynamic
cycle in [redox potentials and pKa](/algorithm/redox-pka). The output is a
ranked list of graph environments with pKa estimates.

> **Status.** Available on the Rust, Python and WASM surfaces. It has no
> dedicated CLI command.

<SvgDiagram src="/svg/empirical-pka-flow.svg" alt="Empirical pKa: rule-based screen for acidic and basic sites" />

## Pipeline

Each atom is tested once against the acidic rules and once against the basic
rules. A molecule can therefore return one acidic and one basic site on
different atoms, as imidazole does.

## Rules

Every class of site has a published equation

$$
\mathrm{p}K_a = \mathrm{p}K_a^0 - \rho \sum_i \sigma_i,
$$

where $\mathrm{p}K_a^0$ is the unsubstituted parent, $\rho$ the sensitivity of the class and $\sigma_i$
the constant of each substituent. There are two scales:

- **Hammett** σ, for substituents of the aromatic ring that carries the site (or contains it). It
  depends on the position: ortho, meta or para. A para acceptor next to a lone pair, as in
  4-nitrophenol, uses σₚ⁻.
- **Taft** σ\*, for groups on saturated carbon. The effect is inductive: each carbon passes on 40 %
  of it, and several acceptors on one carbon are worth less than their sum.

The equations and constants are those of Perrin, Dempsey and Serjeant, *pKa Prediction for Organic
Acids and Bases* (1981), and Hansch, Leo and Taft, *Chem. Rev.* **91**, 165 (1991).

### Acidic sites

| Environment | Site | Estimate | Confidence |
|---|---|---|---|
| `carboxylic_acid_oxygen` | O-H on a C=O | `4.66 − 1.62 Σσ*`; on a ring `4.20 − Σσ` | 0.82 |
| `phenol_oxygen` | O-H on an aromatic carbon | `9.99 − 2.23 Σσ` | 0.68 |
| `thiol_sulfur` | S-H | `10.22 − 3.50 σ*`; on a ring `6.62 − 1.8 Σσ` | 0.64 |
| `phosphorus_acid_oxygen` | P(=O)O-H or P(=S)O-H, first proton | phosphoric 2.15 and its esters; phosphonic `2.43 − 1.12 σ*`; phosphinic 3.1 | 0.60 |
| `boron_acid_oxygen` | B-O-H | boric 9.24; aryl `8.83 − 2.1 Σσ`; alkyl 10.4 | 0.60 |
| `arsenic_acid_oxygen` | As(=O)O-H | arsonic 3.5, arsinic 6.2 | 0.50 |
| `sulfonic_acid_oxygen` | S(=O)₂O-H | −2 | 0.50 |
| `ammonium_like` | N⁺-H | that of the free amine, aniline or amidine | 0.62 |
| `pyridinium_like` | N⁺-H in an aromatic ring | that of the free base | 0.60 |
| `sulfonamide_nitrogen` | N-H on S(=O)₂ | aryl `10.0 − 1.1 Σσ`, alkyl `10.8 − 1.9 σ*`, less the group on the nitrogen | 0.60 |
| `pyrrole_like_nitrogen` | N-H of an azole, alone or fused | 17.0, 14.2, 9.8 or 4.9 for 1 to 4 nitrogens in the ring, `− 6.9 Σσₘ` of its substituents | 0.55 |
| `lactam_nitrogen` | N-H of an aromatic ring with C=O or C=S | six-membered 11.7, five-membered 11.9, less the other groups of the ring | 0.50 |
| `imide_nitrogen`, `imide_oxygen` | N-H between two C=O; O-H of the same group drawn as N=C-OH | succinimide 9.6, glutarimide 11.4, barbital 8.0 | 0.60, 0.50 |
| `oxime_oxygen` | C=N-OH | 12.4, less 0.9 for H or aryl on the carbon, 3.1 for C=O | 0.60 |
| `hydroxamic_acid_oxygen` | O-H on the nitrogen of an amide | alkyl `9.4 − σ*`, aryl `8.8 − Σσ` | 0.60 |
| `n_hydroxy_azole_oxygen` | N-hydroxytriazoles | 4.6 | 0.50 |
| `enol_oxygen` | HO-C=C next to C=O | cyclic vinylogous acid 4.5, open chain 8.2, 1,2-diketone 9.5 or 10.7 | 0.50 |
| `carbon_acid` | C-H on a nitro group or between two acceptors; C4 of a 1-aryl-5-pyrazolone | nitromethane 10.2, acetylacetone 9.0, malonate 13.3; edaravone 7.0 | 0.50 |
| `alcohol_oxygen` | O-H on saturated carbon | `15.9 − 1.42 Σσ*`; 1.2 less for the 2′,3′-diol of a riboside (adenosine 12.4) | 0.50 |
| `sulfinic_acid_oxygen` | S(=O)O-H | aryl 1.8, alkyl 2.3 | 0.50 |
| `selenol_selenium` | Se-H | `7.0 − 3.50 σ*`; on a ring `5.9 − 1.8 Σσ` | 0.50 |
| `thioamide_nitrogen` | N-H of a thioamide, without aryl on the nitrogen | alkyl `13.4 − σ*`, aryl `12.8 − Σσ`; 11.0 next to C=O or C=S, as in dithiooxamide | 0.40 |
| `hydrazide_nitrogen` | N-H of a hydrazide | aryl `12.5 − 2.8 Σσ`: benzohydrazide 12.5, isoniazid 10.8; alkyl `13.1 − σ*` | 0.40 |

The group on the nitrogen of a sulfonamide lowers its pKa by 1.7 + 1.74 Σσ for an aryl group (sulfonanilides), 5.1
for an acyl group (8.0 in a ring, as in saccharin) and 8.5 for a second sulfonyl; N-methyl raises it by
1.2. In a heteroaryl group (the sulfa drugs) each ring nitrogen lowers it by 2.2, an oxygen by 2.7 and a
sulfur by 1.4.

A six-membered ring fused to an azole with two or more nitrogens lowers the pKa of its N-H by 1.4, each
nitrogen in that ring by 1.95 more and each C=O by 2.0; its substituents count as 2.9 times the mean of
σₘ and σₚ. This gives benzimidazole 12.8, purine 8.9 and theophylline 8.8. In a pyrrole or an indole an
acceptor on the five-membered ring conjugates with the anion and counts as the mean of σₘ and σₚ⁻:
indole-3-carbaldehyde 12.8 (measured 12.4), 3-acetylindole 12.8 (13.0).

The 1-aryl-5-pyrazolones give the same pKa, 7.0, in their three tautomers (C-H, N-H and O-H). An acyl group on
C4 lowers it by 3.1, as in triacetylmethane. For alkyl hydrazides and aryl thioamides there was no reference
compound: the step from alkyl to aryl (0.6) and the sensitivities are those of the hydroxamic acids.

In a lactam ring, each further C=O lowers the pKa by 2.2, C=S in place of C=O by 1.7 (0.4 for a second
one), a ring O or S by 2.4, and a ring nitrogen by 2.8. In a six-membered ring a nitrogen bonded to the N-H
counts less: 1.2, or 0.2 with two C=O. A cyclic hydrazide, NH-N between two C=O, is 3.8 lower (maleic
hydrazide 5.7, urazole 5.8). Substituents count as 4 σₘ; a para donor as 4 σₚ, and an acceptor next to the
N-H of a six-membered ring as 4 times its ortho constant for pyridines. In a fused six-membered ring each C=O lowers it by
2.0 and each nitrogen by 0.75 (1.8 if the lactam ring has five atoms, as in 8-hydroxypurine 8.2). N3-H of a
xanthine is 1.8 lower, and 3.5 lower in xanthosine and uric acid; N1-H of an 8-alkyl-7-oxolumazine is 1.7
lower.

In an imide ring, each C=O beyond two lowers the pKa by 3.4 (the barbiturates), a ring O by 3.5, S by 2.9,
C=S by 0.7, and each aryl group on a ring carbon by 0.5. A C-H acid with two acceptors starts from 27 and
loses 11.0 for an aldehyde, 9.0 for a ketone, 7.9 for C≡N, 7.2 for a sulfone and 6.85 for an ester or
amide; a six-membered 1,3-dione ring loses 3.7 more and each alkyl group on the carbon adds 2.0.

### Basic sites

The value is the pKa of the conjugate acid.

| Environment | Site | Estimate | Confidence |
|---|---|---|---|
| `aliphatic_amine` | N with single bonds to saturated groups | primary 10.64, secondary 11.0, tertiary 10.75 − 0.32 per N-methyl, minus the losses below | 0.75 |
| `aniline_like` | N on an aromatic carbon | `4.60`, `4.85` or `5.12` for primary, secondary and tertiary, `− 2.88 Σσ` | 0.55 |
| `aromatic_nitrogen` | ring N with a free lone pair | pyridines `5.25 − 5.90 Σσ`; azoles by their heteroatoms, `− 9 Σσₘ` of their substituents; corrections below | 0.60 |
| `amidine_nitrogen` | C=N with nitrogen on the carbon | amidine 12.4, guanidine 13.6; H on the carbon 0.9 less; less 5.3 for each acyl and `2.8 + 2 Σσ` for each aryl on the nitrogens (2.0 if it closes a ring), `0.8 + 1.4 Σσ` for an aryl on the carbon, and half the losses below for the chains; amidoximes 4.9; imines of aromatic rings 12.2 | 0.60 |
| `imine_nitrogen` | C=N without nitrogen on the carbon | 7.1; 5.3 with O or S on the carbon; less 1.8 for N-N, 3.0 for N-aryl and 1.0 for C-aryl | 0.50 |
| `enamine_carbon` | carbon beta to the nitrogen of a cyclic enamine, where the proton goes | tertiary 11.9 in a five-membered ring and 11.4 in a six-membered one; with N-H 7.1, as the imine | 0.50 |
| `indolizine_carbon` | C3 of an indolizine | 3.9, and alkyl groups `− 5.9 Σσₚ` except on C3 | 0.50 |
| `pyridone_oxygen` | O of an N-alkylated 4-pyridone | `3.3 − 5.9 Σσₘ`; 4-quinolone 2.4 | 0.50 |
| `phosphine_phosphorus` | P with three single bonds | trimethyl 8.65; less 2.0 per phenyl, 4.75 per hydrogen and 2.67 σ\* for the alkyl groups | 0.50 |
| `arsine_oxide_oxygen` | As=O without O-H, or cacodylic acid | 3.75, less 0.92 per aryl; cacodylic acid 1.6 | 0.50 |

The acceptors of an amine do not saturate as σ\* does, so each one lowers the pKa by its own amount and
the amounts add up. These are the losses when the acceptor is on the carbon next to the nitrogen; each
further carbon halves them:

| C≡N | F | Cl, Br, I | ester, ketone, acid | amide | C≡C | OR | OH | NR₂ | aryl | C=C |
|---|---|---|---|---|---|---|---|---|---|---|
| 5.3 | 3.3 | 3.7 | 2.9 | 2.6 | 2.5 | 2.5 | 2.3 | 1.5 | 1.3 | 1.15 |

Other groups lose 1.5 σ\*. An amide or sulfonamide nitrogen loses 3.0 or 3.6. The same losses apply to the chains of N-alkylanilines,
which gain up to 2.2 for each bulky group on the nitrogen and 1.0 for a group ortho to NR₂ (N,N-diethylaniline 6.6). Hydrazines start
from 8.0; the free end of an arylhydrazine is 5.2 and that of a hydrazide 3.2. Hydroxylamines keep the
Taft equation (`13.23 − 3.14 Σσ*` for a primary one).

A nitrogen in a ring fused to that of the site also counts: σ = 0.3 in a pyridine, 1.6 pKa units each in
a benzimidazole, which gives purine. Each C=O of that ring lowers the pKa of the imidazole nitrogen by
1.9, as in theophylline.

Six-membered aromatic rings have these corrections:

| Case | Change | Example (measured) |
|---|---|---|
| Benzo ring on one side | −0.35 | quinoline 4.9 |
| Groups on a benzo ring next to the nitrogen | `− 2.8 Σσ`: para constant at C7 of quinoline (3.4 in acridines), meta constant elsewhere | 7-aminoquinoline 6.65 |
| Amino group in a diazine or triazine | +0.65 | 2-aminopyrimidine 3.45 |
| Another amino group, if one is already ortho or para | none for a second ortho or a meta one, except in triazines | 2,3-diaminopyridine 6.9 |
| N or O in the ring fused to a diazine | −0.75 each (S −1.5) | adenosine 3.5 |
| Fused pyrimidine with only H at C4 | +2.1, and the previous row does not apply | quinazoline 3.5, pteridine 4.05 |
| Fused pyrrole | +3.0; +1.7 for 4-azaindole; −0.6 for 7-azaindole | 5-azaindole 8.3 |
| Exocyclic C=N on the ring | starts from 12.2; 1.4 less between two nitrogens, 0.8 more if N-alkylated | 1-methyl-2-iminopyrimidine 10.8 |

The cation of quinazoline or pteridine adds water at C4, which makes the measured pKa higher than that of
the ring itself; purines do not do it.

A nitrogen next to C=O, C=S, C=N, C≡N, S=O or P=O (amide, urea, sulfonamide) is not a base, nor is
one whose lone pair belongs to the aromatic sextet, as in pyrrole. The confidence is a fixed weight
of the rule, not an error bar.

## Error

Mean absolute error against measured values in water at 25 °C, in pKa units:

| Class | Acids | Mean | Largest |
|---|---|---|---|
| Carboxylic acids | 25 | 0.10 | 0.28 (cyanoacetic) |
| Phenols | 18 | 0.10 | 0.49 (4-methoxyphenol) |
| Anilines | 13 | 0.05 | 0.22 |
| Pyridines | 14 | 0.26 | 1.03 (4-acetylpyridine) |
| Aliphatic amines | 27 | 0.11 | 0.55 (N-methylmorpholine) |

Read these as the error for common substituents. The constants, except those of the amines, were not
fitted to this list, but constants of that kind, the ortho ones above all, come from measurements of the
same simple compounds. The constants of the amines do come from the list: the parents from its alkyl
amines and most losses from its primary amines. Only four of its amines with acceptors were left out of
that (morpholine, N-methylmorpholine, DABCO and diethanolamine), with a mean error of 0.28. Expect more
for unusual groups.
`scripts/validation/fit_pka_classes.py` holds the list and repeats the measurement.

### Against the IUPAC dataset

A wider test: the IUPAC Digitized pKa Dataset v2.4a. One value per molecule, the median of its first
pKa in water at 15 to 30 °C, without the entries marked uncertain, molecules with acidic and basic sites
at the same time, or those of the list above. A weak acid may have a weaker base beside it, because
purines and oximes always do. Errors in pKa units:

| Environment | Molecules | Median, first run | Median, now | Mean, now | 90 % below |
|---|---|---|---|---|---|
| `aromatic_nitrogen` | 978 | 1.07 | 0.40 | 0.65 | 1.66 |
| `aliphatic_amine` | 745 | 0.35 | 0.29 | 0.45 | 1.15 |
| `carboxylic_acid_oxygen` | 572 | 0.27 | 0.24 | 0.43 | 0.92 |
| `aniline_like` | 246 | 0.38 | 0.23 | 0.47 | 1.18 |
| `phenol_oxygen` | 231 | 0.40 | 0.32 | 0.52 | 1.10 |
| `lactam_nitrogen` | 161 | — | 0.64 | 0.81 | 1.69 |
| `amidine_nitrogen` | 132 | 5.10 | 0.31 | 0.71 | 1.76 |
| `pyrrole_like_nitrogen` | 97 | 3.17 | 0.35 | 0.57 | 1.36 |
| `imide_nitrogen` | 36 | — | 0.10 | 0.17 | 0.37 |
| `carbon_acid` | 37 | — | 0.44 | 1.14 | 3.06 |
| `imine_nitrogen` | 33 | — | 0.68 | 1.09 | 2.58 |
| `hydroxamic_acid_oxygen` | 27 | — | 0.14 | 0.29 | 0.69 |
| `sulfonamide_nitrogen` | 26 | — | 0.07 | 0.15 | 0.37 |
| `oxime_oxygen` | 20 | — | 0.15 | 0.28 | 0.58 |
| `alcohol_oxygen` | 23 | — | 0.25 | 0.83 | 0.94 |
| `enol_oxygen` | 15 | — | 0.36 | 0.56 | 1.63 |

Only the first run is independent. It showed rules that were wrong (azo groups taken as amino groups,
azoles without their substituents, amidoximes as amidines), which were then corrected with the values of
simple reference compounds. No constant was fitted to the dataset, but the current values were
measured after looking at its largest errors. The rules of the other weak acids and of the imines, which 3.6.0 did not have (—) or gave without substituents, were written after
seeing part of these values, so their errors are those of a check, not of a prediction. Many of those
molecules, the sulfonamides and barbiturates above all, are also close relatives of the compounds that
define the constants. The values of those reference compounds are the usual textbook ones; they have not
been traced one by one to their original source.

Lactams of pteridines and of other rings with several heteroatoms can be off by 2 to 3 units, and so can C-H
acids with bulky groups or a ring on one side. Diazines fused to
other rings with several heteroatoms can be off by 2 to 4 units, and an amidine inside a larger conjugated system can be off by several units.

The environments with fewer than 15 molecules are not in the table. Among them, the median error is 0.53 for
13 indolizines and 0.09 for 8 enamines, but up to 1.5 for a methylated indolizine and 2.4 for an enamine
with N-H; the phosphines were not measured.

Another 15 acids are estimated above 13, where water hides them, although their measured value is lower, by
0.3 to 5 units:

- In four dihydropteridines and similar rings the acid is probably an amide, urea or thiourea N-H on a
  pyrazine or pyrimidine. That class has no rule, because no independent reference value was found. The
  hydroxyl of a fifth one, next to two ring nitrogens, is also estimated too high.
- Two deoxy sugars are drawn as open-chain aldehydes, but in water they are rings with a more acidic O-H.
  Draw the ring: the error goes from 1.5 to about 0.5.
- Three amines with an alcohol or an imidazole and two alcohols of a thiooxamide have measured values 3 to 4 units below those of
  their parent compounds, and 2-hydroxyacetophenone too. No cause was found.
- Dichloroethanol and a formylindole are off by less than 1.

There is no site at all in 73 molecules. The largest groups are hydroxytriazenes (without an independent source
for a rule), hydrates of aldehydes and trifluoroketones (draw the hydrate instead), dihydropteridines, and
simple amides and urea. The last are left out on purpose: with a pKa of −0.6 to 0.1 they are not bases in water.

> Zheng, J. W. and Lafontant-Joseph, O. (2026) IUPAC Digitized pKa Dataset, v2.4a. © 2026 International
> Union of Pure and Applied Chemistry, CC BY-NC 4.0. <https://doi.org/10.5281/zenodo.7236452>

The dataset is not part of sci-form. `scripts/validation/measure_pka_iupac.py` repeats the measurement
on a downloaded copy.

## Measured examples

These values were produced by the Python binding; Rust and WASM return the same.

| SMILES | Acidic site | Basic site |
|---|---|---|
| `CC(=O)O` | 4.66 `carboxylic_acid_oxygen` | — |
| `OC(=O)C(F)(F)F` | 0.34 `carboxylic_acid_oxygen` | — |
| `c1ccccc1O` | 9.99 `phenol_oxygen` | — |
| `Oc1ccc([N+](=O)[O-])cc1` | 7.20 `phenol_oxygen` | — |
| `CCS` | 10.57 `thiol_sulfur` | — |
| `CP(=O)(O)O` | 2.43 `phosphorus_acid_oxygen` | — |
| `OB(O)c1ccccc1` | 8.83 `boron_acid_oxygen` | — |
| `CCN` | — | 10.64 `aliphatic_amine` |
| `c1ccncc1` | — | 5.25 `aromatic_nitrogen` |
| `CN(C)c1ccncc1` | — | 9.97 `aromatic_nitrogen` |
| `c1cc[nH]c1` | 17.00 `pyrrole_like_nitrogen` | — |
| `c1cnc[nH]1` | 14.20 `pyrrole_like_nitrogen` | 7.00 `aromatic_nitrogen` |
| `c1ncc2[nH]cnc2n1` (purine) | 8.90 `pyrrole_like_nitrogen` | 2.30 `aromatic_nitrogen` |
| `Cn1c(=O)c2[nH]cnc2n(C)c1=O` (theophylline) | 8.80 `pyrrole_like_nitrogen` | 1.70 `aromatic_nitrogen` |
| `O=c1cc[nH]c(=O)[nH]1` (uracil) | 9.50 `lactam_nitrogen` | — |
| `NS(=O)(=O)c1ccccc1` | 10.00 `sulfonamide_nitrogen` | — |
| `CC(C)=NO` | 12.40 `oxime_oxygen` | — |
| `CC(=O)NO` | 9.40 `hydroxamic_acid_oxygen` | — |
| `CCC1(CC)C(=O)NC(=O)NC1=O` (barbital) | 8.00 `imide_nitrogen` | — |
| `CC(=O)CC(C)=O` | 9.00 `carbon_acid` | — |
| `CCO` | 15.90 `alcohol_oxygen` | — |
| `CC1=NCCC1` | — | 7.10 `imine_nitrogen` |
| `Nc1ccccc1` | — | 4.60 `aniline_like` |
| `CN(C)c1ccccc1` | — | 5.12 `aniline_like` |
| `NC(=N)N` | — | 13.60 `amidine_nitrogen` |
| `CC(=O)N` | — | — |
| `CC(=O)Nc1ccccc1` | — | — |
| `[NH4+]` | 9.25 `ammonium_like` | — |
| `c1cc[nH+]cc1` | 5.25 `pyridinium_like` | — |
| `C[N+](C)(C)C` | — | — |
| `O=[N+]([O-])c1ccccc1` | — | — |
| `C` | — | — |

The last rows are the regression cases for false positives: a quaternary
ammonium and a nitro group must not produce an acidic site, and methane has no
ionizable site.

## API

```rust
let result = sci_form::compute_empirical_pka("c1cc[nH]c1")?;
for site in &result.acidic_sites {
    println!("{} {:?} pKa={:.2}", site.environment, site.atom_index, site.estimated_pka);
}
```

```python
import sci_form

result = sci_form.compute_empirical_pka("c1cc[nH]c1")
print(result.acidic_sites[0].environment, result.acidic_sites[0].estimated_pka)
```

```typescript
import { compute_empirical_pka } from 'sci-form-wasm';

const result = JSON.parse(compute_empirical_pka('c1cc[nH]c1'));
console.log(result.acidic_sites[0].environment, result.acidic_sites[0].estimated_pka);
```

Python also keeps the deprecated alias `empirical_pka`. The result fields are
`acidic_sites`, `basic_sites` and `notes`; each site has `atom_index`,
`site_type`, `environment`, `estimated_pka` and `confidence`.

## Validation and limits

- Invalid or empty SMILES are rejected (`ValueError` in Python, `{"error": ...}`
  in WASM).
- Acidic sites are sorted by increasing pKa; basic sites by decreasing pKa.
- Each site is estimated with the others in the state drawn: a second dissociation needs the SMILES of
  the anion.
- The values are for water at 25 °C. Intramolecular hydrogen bonds, steric effects and ring strain are
  not described.
- Carboxylate (`CC(=O)[O-]`) has no O-H and therefore no acidic site; pass the
  neutral acid form when screening.
- Simple ketones, esters, amides and nitriles (C-H and N-H acids weaker than water), open-chain enamines and
  the protonation of C=O groups other than 4-pyridones are not covered. Tautomers are not enumerated: an oxopurine drawn as its enol
  is estimated as a phenol. An amide drawn as `N=C(O)` in a ring that is not aromatic counts as the amide.
- For a substituent without tabulated constants use the calibrated quantum cycle in
  [redox potentials and pKa](/algorithm/redox-pka#calibrated-pka).
