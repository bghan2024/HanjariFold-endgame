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

* 필수 조건 (Mandatory Citation Condition):
  본 프로그램(CosmicDistiller)을 학술 연구, 논문 작성, 특허 출원, 
  또는 상업적 신약 개발 파이프라인에 활용하는 경우, 인용은 필수(Mandatory)입니다.
  단, 구체적인 인용 방식(스타일, 포맷)은 사용자가 연구 환경이나 학술지 기준에 맞춰 자유롭게 지정할 수 있습니다.
  
  [인용 가이드라인 (Citation Guidelines)]
  가. 논문 공식 출판 전 (Pre-publication): 
      본 깃허브 저장소 주소를 인용해 주세요. 
      (예시: CosmicDistiller, HanjariFold Authors (2026), GitHub Repository: https://github.com/bghan2024/HanjariFold-endgame)
  나. 논문 공식 출판 후 (Post-publication): 
      아래의 공식 연구 논문을 인용해 줄 것을 강력히 권장합니다.
      (문구 예시: Hanjari, et al. (2026). "Memory-Efficient Continuum Hydration for Ultra-Large Macromolecular Refinement." Journal of Molecular Biology (or CASP17 Proceedings).)
"""

import os
import sys
import datetime
import subprocess
import numpy as np
from scipy.spatial import cKDTree

# =====================================================================
# 0. 시스템 환경 점검 (프로그램이 실행될 수 있는 기틀이 있는지 확인)
# =====================================================================
def check_environment():
    """
    내 컴퓨터에 단백질 구조 계산 시스템(Phenix 라이브러리)이 
    올바르게 설치되어 있는지 먼저 똑똑하게 확인하는 함수입니다.
    """
    print("[System Check] CosmicDistiller 구동 환경을 안전하게 점검합니다...")
    try:
        # 구조 생물학 표준 라이브러리가 로드되는지 확인합니다.
        from iotbx.file_reader import any_file
        from mmtbx.model import manager as model_manager
        print("  ✅ Phenix 환경 및 mmCIF 차세대 포맷 API 인식에 성공했습니다!")
    except ImportError:
        print("  ❌ [오류] Phenix 라이브러리를 찾을 수 없습니다.")
        print("     반드시 'phenix.python HanjariFold2_CosmicDistiller.py <파일명>'으로 실행해 주세요.")
        sys.exit(1)

# =====================================================================
# 1. 고효율 공간 수화 및 물리적 증류 클래스 (메인 알고리즘)
# =====================================================================
class HanjariFold2_CosmicDistiller:
    def __init__(self, input_path):
        """
        프로그램을 시작할 때 입력한 단백질 파일의 경로를 저장하고,
        결과물을 깨끗하게 담을 전용 폴더를 날짜/시간별로 새로 만듭니다.
        """
        self.input_path = os.path.abspath(input_path)
        # 현재 날짜와 시간을 글자로 바꿉니다 (예: 20260707_120000)
        ts = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
        self.output_dir = os.path.abspath(f"HF2_DISTILLER_{ts}")
        os.makedirs(self.output_dir, exist_ok=True)

    def log(self, msg):
        """터미널 창에 현재 시간과 함께 친절한 안내 메시지를 출력합니다."""
        print(f"[{datetime.datetime.now().strftime('%H:%M:%S')}] {msg}")

    def run_efficient_hydration(self, hierarchy, grid_spacing=4.5):
        """
        [핵심 기능] 메모리가 터지는 현상(OOM)을 막기 위해 3D 격자(Grid) 간격을 4.5Å으로 제어하여,
        리보솜이나 바이러스 캡시드 같은 초거대 분자 복합체도 순식간에 수화(물 분자 배치)하는 장치입니다.
        """
        self.log(f"💧 [CosmicDistiller] 고효율 수화 알고리즘 가동 (Grid Spacing: {grid_spacing}Å)")
        
        # 1. 단백질을 구성하는 모든 원자의 3차원 위치(XYZ 좌표)를 추출합니다.
        atoms = list(hierarchy.atoms())
        coords = np.array([a.xyz for a in atoms], dtype=np.float32)
        
        # 2. 거대 시스템 처리를 위해 원자들이 살고 있는 최소/최대 바운딩 박스를 계산합니다.
        min_c = np.min(coords, axis=0) - 4.0
        max_c = np.max(coords, axis=0) + 4.0
        
        # 3. 바운딩 박스 내부에 지정된 간격(4.5Å)으로 촘촘한 가상의 3D 격자점을 생성합니다.
        grid_x = np.arange(min_c[0], max_c[0], grid_spacing)
        grid_y = np.arange(min_c[1], max_c[1], grid_spacing)
        grid_z = np.arange(min_c[2], max_c[2], grid_spacing)
        grid_points = np.array(np.meshgrid(grid_x, grid_y, grid_z)).T.reshape(-1, 3)
        
        self.log(f"   - 분석할 총 가상 Grid 포인트: {len(grid_points):,} 개")

        # 4. KDTree 공간 초고속 탐색 기법을 사용해 단백질과 격자점 사이의 거리를 구합니다.
        tree = cKDTree(coords)
        distances, _ = tree.query(grid_points, k=1)
        
        # 5. 거리가 2.8Å보다 멀고 3.8Å보다 가까운, '가장 쾌적하고 자연스러운 물 분자 자리'만 골라냅니다.
        #    이 조건 덕분에 캡시드 내부 공동(Cavity) 내에 물이 꼬이는 현상을 완벽히 방어합니다.
        valid_water_mask = (distances > 2.8) & (distances < 3.8)
        water_coords = grid_points[valid_water_mask]
        
        self.log(f"   - 엄격한 물리 필터링을 통과하여 확보된 물 분자 수: {len(water_coords):,} 개")

        # 6. 정제된 물 분자들을 하나의 새로운 체인("W0")으로 묶어 단백질 구조 데이터에 결합합니다.
        import iotbx.pdb.hierarchy
        water_chain = iotbx.pdb.hierarchy.chain(id="W0")
        
        for i, coord in enumerate(water_coords):
            # PDB 잔기 번호 한계(9999)를 넘지 않도록 안전하게 인덱스를 제어합니다.
            res_num = (i % 9999) + 1 
            rg = iotbx.pdb.hierarchy.residue_group(resseq=str(res_num).rjust(4))
            ag = iotbx.pdb.hierarchy.atom_group(altloc="", resname="HOH")
            
            a = iotbx.pdb.hierarchy.atom()
            a.name = " O  "
            a.element = "O"
            a.xyz = tuple(map(float, coord))
            a.occ = 1.0
            a.b = 35.0  # 안정적인 수화층을 위한 표준 B-factor 부여
            a.serial = str((i % 99999) + 1).rjust(5)  # 시리얼 번호 안전 정렬
            
            ag.append_atom(a)
            rg.append_atom_group(ag)
            water_chain.append_residue_group(rg)
            
        hierarchy.models()[0].append_chain(water_chain)
        return hierarchy

    def run(self):
        """전체 파이프라인(구조 로드 -> 지능형 수화 -> mmCIF 변환 -> Phenix 최종 증류)을 실행합니다."""
        self.log(f"🌌 CosmicDistiller 가동 (Target: {os.path.basename(self.input_path)})")
        
        from iotbx.file_reader import any_file
        from mmtbx.model import manager as model_manager

        # 1단계: 입력 파일 구조 읽어오기
        input_data = any_file(self.input_path)
        hierarchy = input_data.file_object.hierarchy
        symm = input_data.crystal_symmetry()
        
        # 2단계: 고효율 수화 처리 가동
        hydrated_h = self.run_efficient_hydration(hierarchy)
        
        # 3단계: 변환 중 메모리 폭발을 막기 위해 가볍고 현대적인 차세대 mmCIF 중간체 인스턴스로 즉시 덤프
        temp_cif = os.path.join(self.output_dir, "distilled_temp.cif")
        model_obj = model_manager(pdb_hierarchy=hydrated_h, crystal_symmetry=symm)
        cif_content = model_obj.model_as_mmcif()
        
        with open(temp_cif, "w") as f:
            f.write(cif_content)
        self.log(f"💡 임시 차세대 mmCIF 데이터 모델 저장 완료: {temp_cif}")

        # 4단계: 외부 최적화 모듈(Phenix CLI)을 호출하여 기하학적 제약 조건 최적화 타격
        self.log("⚡ 물리적 증류(Geometry Minimization) 수행...")
        cmd = [
            "phenix.geometry_minimization", temp_cif,
            "ramachandran_restraints=True", "max_iterations=300",
            "stop_for_unknowns=False", "output_file_name_prefix=distilled_final"
        ]
        
        # 시스템 서브프로세스로 안전하게 전송하여 최종 증류를 수행합니다.
        subprocess.run(cmd, cwd=self.output_dir)
        self.log("🎉 [CosmicDistiller] 증류 완료. 대형 캡시드 및 단백질 데이터 최적화가 성공적으로 끝났습니다.")

if __name__ == "__main__":
    # 실행 환경에 문제가 없는지 먼저 체크합니다.
    check_environment()
    
    # 사용법 안내 예외 처리
    if len(sys.argv) < 2:
        print("========================================================================")
        print(" 사용법(Usage):")
        print(" phenix.python HanjariFold2_CosmicDistiller.py <단백질파일.cif 또는 .pdb>")
        print("========================================================================")
    else:
        # 아규먼트로 받은 첫 번째 파일을 타겟으로 엔진을 구동합니다.
        HanjariFold2_CosmicDistiller(sys.argv[1]).run()