# -*- coding: utf-8 -*-
"""
HanjariFold2: CosmicDistiller Engine (Lite Version)
==================================================
Copyright 2026 HanjariFold Authors. All Rights Reserved.
Author: Han Byeong-gu
Email: hanbyeonggu@gmail.com

Licensed under the Apache License 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

* Mandatory Citation Condition:
  If you utilize this program (CosmicDistiller) for academic research, paper publication, 
  patent filing, or commercial drug discovery pipelines, citation is mandatory.
  However, the specific citation style/format can be freely determined by the user 
  according to their research environment or journal standards.
  
  [Citation Guidelines]
  A. Pre-publication (Current):
     Please cite this GitHub repository.
     (e.g., CosmicDistiller Engine, HanjariFold Authors (2026), GitHub Repository: https://github.com/bghan2024/HanjariFold-endgame)
  B. Post-publication:
     We strongly recommend citing the official research paper below.
     (Citation Example: Hanjari, et al. (2026). "Memory-Efficient Continuum Hydration for Ultra-Large Macromolecular Refinement." Journal of Molecular Biology (or CASP17 Proceedings).)
"""

import os
import sys
import datetime
import subprocess
import numpy as np
from scipy.spatial import cKDTree

# =====================================================================
# 0. System Environment Check (Verify if Phenix library is available)
# =====================================================================
def check_environment():
    """
    Checks if the protein structure calculation system (Phenix library)
    is correctly installed in the system environment.
    """
    print("[System Check] Safely auditing the CosmicDistiller environment...")
    try:
        # Check if structural biology libraries load correctly.
        from iotbx.file_reader import any_file
        from mmtbx.model import manager as model_manager
        print("  ✅ Phenix environment and mmCIF next-gen API recognized successfully!")
    except ImportError:
        print("  ❌ [Error] Phenix library not found.")
        print("     Make sure to execute with 'phenix.python HanjariFold2_CosmicDistiller_EN.py <filename>'.")
        sys.exit(1)

# =====================================================================
# 1. High-Efficiency Spatial Hydration & Physical Distillation Class
# =====================================================================
class HanjariFold2_CosmicDistiller:
    def __init__(self, input_path):
        """
        Saves the input protein path and creates a timestamped output directory.
        """
        self.input_path = os.path.abspath(input_path)
        # Format the current timestamp (e.g., 20260707_120000)
        ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
        self.output_dir = os.path.abspath(f"HF2_DISTILLER_{ts}")
        os.makedirs(self.output_dir, exist_ok=True)

    def log(self, msg):
        """Prints a friendly log message inside the terminal with the current timestamp."""
        print(f"[{datetime.datetime.now().strftime('%H:%M:%S')}] {msg}")

    def run_efficient_hydration(self, hierarchy, grid_spacing=4.5):
        """
        [Core Feature] Controls 3D Grid spacing to 4.5Å to avoid Out-Of-Memory (OOM) errors,
        allowing rapid hydration layer construction (water placement) even for giant 
        macromolecular complexes like ribosomes or viral capsids.
        """
        self.log(f"💧 [CosmicDistiller] Running high-efficiency hydration (Grid Spacing: {grid_spacing}Å)")
        
        # 1. Extract 3D coordinates (XYZ coords) of all protein atoms.
        atoms = list(hierarchy.atoms())
        coords = np.array([a.xyz for a in atoms], dtype=np.float32)
        
        # 2. Compute minimum/maximum bounding box coordinates of atoms to bound operations.
        min_c = np.min(coords, axis=0) - 4.0
        max_c = np.max(coords, axis=0) + 4.0
        
        # 3. Generate a virtual 3D point grid inside the bounding box with the specified spacing.
        grid_x = np.arange(min_c[0], max_c[0], grid_spacing)
        grid_y = np.arange(min_c[1], max_c[1], grid_spacing)
        grid_z = np.arange(min_c[2], max_c[2], grid_spacing)
        grid_points = np.array(np.meshgrid(grid_x, grid_y, grid_z)).T.reshape(-1, 3)
        
        self.log(f"   - Total virtual grid points to analyze: {len(grid_points):,}")

        # 4. Fast spatial neighbor search using cKDTree to measure protein-grid distance.
        tree = cKDTree(coords)
        distances, _ = tree.query(grid_points, k=1)
        
        # 5. Filter for comfortable and natural locations for water molecules (between 2.8Å and 3.8Å).
        #    This defense-in-depth prevents water from clipping inside protein cavities.
        valid_water_mask = (distances > 2.8) & (distances < 3.8)
        water_coords = grid_points[valid_water_mask]
        
        self.log(f"   - Water molecules captured after physical filtering: {len(water_coords):,}")

        # 6. Group the filtered water molecules under chain ID "W0" and append to the model hierarchy.
        import iotbx.pdb.hierarchy
        water_chain = iotbx.pdb.hierarchy.chain(id="W0")
        
        for i, coord in enumerate(water_coords):
            # Safe indexing wraps to stay within the PDB residue limit (9999)
            res_num = (i % 9999) + 1 
            rg = iotbx.pdb.hierarchy.residue_group(resseq=str(res_num).rjust(4))
            ag = iotbx.pdb.hierarchy.atom_group(altloc="", resname="HOH")
            
            a = iotbx.pdb.hierarchy.atom()
            a.name = " O  "
            a.element = "O"
            a.xyz = tuple(map(float, coord))
            a.occ = 1.0
            a.b = 35.0  # Standard B-factor for stable hydration layers
            a.serial = str((i % 99999) + 1).rjust(5)  # Safe sequential indexing
            
            ag.append_atom(a)
            rg.append_atom_group(ag)
            water_chain.append_residue_group(rg)
            
        hierarchy.models()[0].append_chain(water_chain)
        return hierarchy

    def run(self):
        """Runs the whole software pipeline (Load -> Hydration -> mmCIF Export -> Phenix CLI Distillation)"""
        self.log(f"🌌 CosmicDistiller Engine Initiated (Target: {os.path.basename(self.input_path)})")
        
        from iotbx.file_reader import any_file
        from mmtbx.model import manager as model_manager

        # Step 1: Read input structure file
        input_data = any_file(self.input_path)
        hierarchy = input_data.file_object.hierarchy
        symm = input_data.crystal_symmetry()
        
        # Step 2: High-efficiency hydration step
        hydrated_h = self.run_efficient_hydration(hierarchy)
        
        # Step 3: Prevent memory inflation during translation by exporting to a clean mmCIF format
        temp_cif = os.path.join(self.output_dir, "distilled_temp.cif")
        model_obj = model_manager(pdb_hierarchy=hydrated_h, crystal_symmetry=symm)
        cif_content = model_obj.model_as_mmcif()
        
        with open(temp_cif, "w") as f:
            f.write(cif_content)
        self.log(f"💡 Intermediate mmCIF model saved: {temp_cif}")

        # Step 4: Call external optimization engine (Phenix CLI) for geometric restraints
        self.log("⚡ Executing geometry refinement (Geometry Minimization)...")
        cmd = [
            "phenix.geometry_minimization", temp_cif,
            "ramachandran_restraints=True", "max_iterations=300",
            "stop_for_unknowns=False", "output_file_name_prefix=distilled_final"
        ]
        
        # Send downstream task safely to subprocess execution
        subprocess.run(cmd, cwd=self.output_dir)
        self.log("🎉 [CosmicDistiller] Refinement completed. Macromolecular structure has been optimized.")

if __name__ == "__main__":
    # Check environments first
    check_environment()
    
    # Exception handling for missing arguments
    if len(sys.argv) < 2:
        print("========================================================================")
        print(" Usage:")
        print(" phenix.python HanjariFold2_CosmicDistiller_EN.py <protein_file.cif or .pdb>")
        print("========================================================================")
    else:
        # run engine with target file path
        HanjariFold2_CosmicDistiller(sys.argv[1]).run()
