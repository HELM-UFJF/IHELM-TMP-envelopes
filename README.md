# IHELM-TMP-envelopes

MATLAB code of the paper "Interval holomorphic power flow with
sensitivity-based corner envelopes for uncertain loads and distributed
generation" (IHELM/TMP), submitted to Electric Power Systems Research.

Authors: Glaucus R. S. Lima, Edimar J. Oliveira, Leonardo W. Oliveira
(Graduate Program in Electrical Engineering, Federal University of Juiz de
Fora, Brazil).

## What the code does

The method obtains the envelope of bus voltage magnitudes and angles, and of
generator reactive power, under uncertain loads and distributed generation.
It uses the canonical holomorphic embedding load flow (HELM) with the Total
Multiplication of Polynomials (TMP) recursion, differentiates the recursion
with respect to each uncertain injection, selects the corners of the
uncertainty box from the signs of the sensitivities and solves only those
corners. No Newton-Raphson iteration is used in the method, in the Monte
Carlo reference or in the verification vertices. Newton-Raphson appears only
in Main_00_Verificacao.m, as a sanity check of the HELM solver.

Reactive power limits are handled by PV-to-PQ switching. Competing methods
(second-order Taylor, Affine Arithmetic with Krawczyk, and the IHELM of
Lima et al., Electric Power Systems Research 226 (2024) 109921) are
implemented in the folders funcoes/ and intervalos/.

## Requirements

- MATLAB R2018a or later, no toolbox required.
- The folder intlab/ contains only two scripts that export the inputs of the
  original IHELM and read its results. They require INTLAB, which is not
  included. INTLAB is available from the author S. M. Rump
  (https://www.tuhh.de/ti3/rump/intlab/).
- The code was developed and checked in GNU Octave 8.4 and run in MATLAB
  R2018a for the final results of the paper.

## How to run

Open MATLAB in the folder that contains the Main_*.m scripts and run them in
order. Each Main adds all subfolders to the path and writes its results to
resultados/. Full instructions, expected values and run times are in
README.txt.

| Script | Content |
|---|---|
| Main_00_Verificacao.m | Quick test (about 1 min), 14-bus system, d = 5% |
| Main_01_Estudo_Principal.m | Main study: 14, 30, 57 and 118 buses, d = 1 to 5%, nominal and x1.5 loading |
| Main_02_Tabelas.m | Tables of VSI, AI, width ratio, coverage and CPU times |
| Main_03_Limites_Reativo_6barras.m | Reactive limits in the 6-bus system |
| Main_04_Curva_PV_Barra30.m | Interval PV curve at bus 30 of the 30-bus system |
| Main_07_Limites_Todos_Sistemas.m | Reactive limits in the 14-, 30-, 57- and 118-bus systems |
| Main_08_Geracao_Distribuida.m | Uncertain loads and distributed generation with reactive limits |
| Main_09_Consolida_Tabelas.m | Consolidates resultados/*.mat into CSV files |
| Main_05, Main_06 | Exchange with INTLAB for the original IHELM |

The adaptive Monte Carlo makes Main_01, Main_03, Main_04, Main_07 and
Main_08 slow (hours). Main_01 has a "rapido" flag for a test run in minutes.

## Folders

- funcoes/    : envelope method, Monte Carlo, Taylor, Affine Arithmetic, indices
- nucleo/     : HELM solver (TMP recursion, Wynn approximants)
- intervalos/ : interval arithmetic library (classes iv and civ)
- sistemas/   : test-system data (IEEE 14, 30, 57, 118 and the 6-bus case)
- resultados/ : saved results used for the tables and figures of the paper
- intlab/     : scripts for the INTLAB comparison (INTLAB not included)

The IEEE test systems are public (Power Systems Test Case Archive,
University of Washington).

## How to cite

If you use this code, please cite the paper (reference to be added at
acceptance) and the archived version of this repository (see CITATION.cff and
the Zenodo record).

## License

MIT License. See LICENSE.
