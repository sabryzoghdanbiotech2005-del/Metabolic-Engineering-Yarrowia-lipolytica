# Metabolic Engineering for Lipid Production in *Yarrowia lipolytica*

This repository contains the complete *in silico* (Bioinformatics) workflow and results for redirecting the carbon flux towards lipid production in the oleaginous yeast *Yarrowia lipolytica*, aiming to enhance biofuel production.

This project is an applied computational study based on **Chapter 7: Metabolic Engineering Strategies**.

## 📌 Project Overview
- **Organism:** *Yarrowia lipolytica* (Oleaginous yeast).
- **Genome-Scale Model:** iMK735 (Kavscek et al., 2015) obtained from the **BioModels Database** (ID: MODEL1510060001).
- **Model Scale:** 1337 Reactions, 1112 Metabolites, 735 Genes.
- **Tools Used:** R Programming (with `xml2`, `Rglpk`, `slam`, `Matrix`, and `ggplot2`).

## 🛠️ Engineering Strategy (In Silico)
1. **Overexpression:** Upregulated **ACC1** (Acetyl-CoA Carboxylase) to push carbon flux toward lipid synthesis (rate-limiting step).
2. **Knockout:** Blocked the peroxisomal **β-oxidation** pathway (POX genes) to prevent lipid degradation.
3. **Redox Balance:** Introduced a heterologous **Transhydrogenase** to convert NADH to NADPH, supplying the necessary "fuel" for lipid production.

## 📊 Key Results
- **3-Fold Increase:** Lipid yield increased significantly due to ACC1 overexpression without compromising the maximum cell growth rate.
- **Safe Knockout:** Knocking out POX genes proved to be safe with minimal collateral impact on other metabolic pathways (unlike ZWF1 knockout, which collapsed the network).
- **Maximum Yield Reached:** Adding the transhydrogenase enzyme bypassed native NADPH supply limits and maximized the theoretical lipid yield (up to 0.3 g/g glucose).
- **Global Flux Redirection:** The carbon flux was successfully redirected from growth pathways (TCA cycle) and the Pentose Phosphate Pathway (PPP) directly towards lipid synthesis.

## 📂 Repository Structure
- 📁 `Scripts/`: Contains the main R script (`Script Metabolic Engineering.R`) used for FBA, FVA, Knockout simulations, and FSEOF analysis.
- 📁 `Figures/`: Contains all the generated plots (e.g., strain comparison, production envelope, knockout effects, flux maps, and sensitivity analysis).
- 📁 `Tables/`: Contains the raw CSV output data from the simulations.

## 🧬 How It Works
The core of the analysis is based on Flux Balance Analysis (FBA), solving the mass balance equation: **S · v = 0**.
- **Knockout (KO):** Setting the lower and upper bounds of a reaction to 0.
- **Overexpression (OE):** Increasing the upper bound of a reaction to simulate higher enzyme capacity.

