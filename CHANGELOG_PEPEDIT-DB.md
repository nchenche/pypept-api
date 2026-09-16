# PEP-EDIT DB MONOMERS CHANGELOG

### public_monomers_2026-09-16_v4.sdf
#### Addition
- dCys_Bn (S-Benzyl-D-Cysteine) - from user request
- aMan (alpha-D-mannopyranose) - from user request

#### Changes
- S (Serine): add R3 to represent the hydroxyl hydrogen of the side chain (-CH2-O-R3, leaving group: H), enabling O-linked modifications such as phosphorylation and glycosylation.
- same for T (Threonine)
- same for Y (Tyrosine)
- same for dS (D-Serine)
- same for dT (D-Threonine)
- same for dY (D-Tyrosine)

#### Fix
- A (Alanine): fix stereochemistry inversion
- same for K (Lysine)
- same for dK (D-Lysine)
- same for Abu (L-2-Aminobutanoic acid)

### public_monomers_2026-04-08_v2.sdf
#### Addition
- AET (2-aminoethenol)
- Dhb (2,3-didehydrobutyrine)
- H2H (Hydrosulfuric acid)

#### Changes
- A (Alanine): add leaving group in -CH3* side chain
- Abu (2-Aminobutanoic acid): add leaving group in -CH2*-CH3 side chain


### public_monomers_2026-04-08_v2.sdf
#### Fix
- Lysine: fix stereochemistry from D- to L-
- D-Lysine: fix stereochemistry from L- to D-

### public_monomers_2026-02-19_v1

#### Addition
- SemaB: Semaglutide branch, cap with R3-OH, no natural analog

#### Changes
- NMe23ABz: change type from 'aa' to 'cap' and subtype to 'cap'
- App: change type from 'aa' to 'other'
- Phe_ab_dehydro: change type from 'aa' to 'other'
- Sta_3xi4xi: change type from 'aa' to 'other'
- Cap: change type from 'aa' to 'other'
- Pqa: change type from 'aa' to 'other'
- NMe2Abz: change type from 'aa' to 'other'
- NMebAla: change type from 'aa' to 'other'
- 2Abz: change type from 'aa' to 'other'
- 3Abz: change type from 'aa' to 'other'
- 4Abz: change type from 'aa' to 'other'
- bAla: change type from 'aa' to 'other'
- NMe24Abz: change type from 'aa' to 'other'
- Sta_3S4S: change type from 'aa' to 'other'
- Bux: change type from 'aa' to 'other'
- NMe4Abz: change type from 'aa' to 'other'
- Abu_23dehydro: change type from 'aa' to 'other'
- Dha: change type from 'aa' to 'other'
- Ala_al: change type from 'aa' to 'cap' and subtype to 'cap'
- Arg_al: change type from 'aa' to 'cap' and subtype to 'cap'
- Asp_al: change type from 'aa' to 'cap' and subtype to 'cap'
- Lys_al: change type from 'aa' to 'cap' and subtype to 'cap'
- Pro_al: change type from 'aa' to 'cap' and subtype to 'cap'
- Gly_al: change type from 'aa' to 'cap' and subtype to 'cap'
- Leu_al: change type from 'aa' to 'cap' and subtype to 'cap'
- Phe_al: change type from 'aa' to 'cap' and subtype to 'cap'


### pepedit_monomers_2025-12-20_v1
- change all "_ol" suffixed monomers as cap (previously 'aa' -> source of bug)
- rebuild D9X and MHX monomers from scratch to change [S+]-[O-] -> S=O (fixed a bug from protonation handling)
