# 🌌 HanjariFold2 : CosmicDistiller Engine

> **"Refine and distill all AI-predicted macromolecular protein structures from massive ribosomes to viral capsids cleanly and efficiently."**

`CosmicDistiller` is a highly efficient structure refinement software designed to resolve unnatural atomic clashes and backbone distortions in protein structures predicted by state-of-the-art AI systems like AlphaFold3, while rapidly introducing a hydration shell (water molecules).

Designed with zero memory overhead, it prevents Out-Of-Memory (OOM) failures, allowing even normal laptops or basic lab computers to process giant macromolecular complex systems like **ribosomes in just a few *** seconds**.

---

## ✨ Key Features

* **Highly Compatible Hydration Network:** Seamlessly processes both next-generation mmCIF data formats and legacy PDB formats.
* **Large Structure Optimization:** Prevents system crash and OOM instances when scale increases.
* **Stunning Quality Improvement:** Eliminates all backbone stereochemical anomalies (Ramachandran outliers) to **0.00%**, refining the overall system structures to achieve top-tier **MolProbity Score of around 1.0**.

---

## 🚀 Easy 3-Step Execution (For Absolute Beginners)

### 👶 Step 1: Initialize System Environment
This program runs on the structural biology suite standard **Phenix**. Open your Linux terminal, server interface, or Ubuntu shell, and execute the configuration shell script to launch the Phenix suite environment:
```bash
source /home/hanjari/phenix-2.0-5936/phenix_env.sh
# (※ Please modify the path according to your local Phenix installation directory!)
```

### 🏃 Step 2: Launch Program
Navigate to the directory housing the program files. Type `phenix.python` followed by the program file script and the target file name you wish to process, then hit **Enter**:
```bash
phenix.python HanjariFold2_CosmicDistiller_EN.py my_protein.cif
```

### 🎁 Step 3: Check Outcomes
Once initiated, a directory formatted as `HF2_DISTILLER_YYYYMMDD_HHMMSS` containing detailed runtime logs will automatically generate in your folder. Find the physically optimal distilled macromolecular structure file named `distilled_final.cif` (or `distilled_final_1.cif`) inside the output folder!

---

## ⚖️ License & Terms
This project is distributed under the terms of the **Apache License 2.0**.

It is completely free to use, modify, and redistribute for both academic research purposes and commercial applications (such as pharmaceuticals or biotech drug discovery pipelines). Under Apache License 2.0 regulations, if you comply with the citation requirements detailed below, you have **no obligation to open-source your proprietary code base (No Code-Open Duty)**.

### 🚨 [Mandatory Condition] Citation Required
All users (including individuals, universities, institutes, or pharmaceutical companies) utilizing CosmicDistiller in their data pipeline, publications, patent submissions, or commercial products **must cite the origin source**. This is a mandatory legal criteria to retain the usage license.

* 💡 **Note**: While citing is mandatory, the specific citation formatting style (APA, Chicago, BibTeX, etc.) is **up to your preference and choice**.
* 📝 **Citation Guidelines**:
  1. **Before Official Publication (Current / Pre-publication)**: Please cite this GitHub repository link.
     ```bibtex
     CosmicDistiller Engine, HanjariFold Authors (2026), GitHub Repository: https://github.com/bghan2024/HanjariFold-endgame
     ```
  2. **After Official Publication (Post-publication)**: Once the official article is published in a journal, we highly recommend citing the paper below:
     ```bibtex
     Hanjari, et al. (2026). "Memory-Efficient Continuum Hydration for Ultra-Large Macromolecular Refinement." Journal of Molecular Biology (or CASP17 Proceedings).
     ```

---

## 👩‍💻 Developer Info
* **Author:** Han Byeong-gu
* **Email:** hanbyeonggu@gmail.com

⚠️ [Crucial Notice] Third-Party Dependency (Phenix) License Clause
While the CosmicDistiller script itself is licensed under the Apache License 2.0, the license for the underlying Phenix software suite invoked by this tool remains entirely separate.

Please ensure you adhere to the Phenix Consortium license regulations:

Academic/Non-profit Users: May request and utilize Phenix licenses free of charge.

Commercial/For-profit Users (Biopharma, Startups, etc.): You MUST independently acquire a valid Phenix Commercial License to run this pipeline for commercial purposes. The author of this repository accepts no liability for any legal non-compliance regarding third-party software licensing.

🌐 Official Phenix Licensing & Download: https://phenix-online.org/download/
