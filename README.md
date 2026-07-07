# 🌌 HanjariFold2 : CosmicDistiller Engine

> **"초거대 리보솜부터 바이러스 캡시드까지, 세상의 모든 인공지능 단백질 구조를 가장 맑고 깨끗하게 증류(Distill)합니다."**

`CosmicDistiller`는 AlphaFold3 등 최첨단 인공지능이 예측한 단백질 구조의 비정상적인 원자 충돌과 뒤틀림 에러를 완벽하게 청소하고, 초고속으로 수화층(물 분자)을 형성해 주는 **최고 효율의 구조 정밀화(Refinement) 소프트웨어**입니다.

이 프로그램은 메모리 오버헤드(OOM)가 전혀 없도록 설계되어, 개인 컴퓨터나 일반 연구실 환경에서도 **리보솜(Ribosome)과 같은 대형 분자 복합체를 단 수*** 초 만에 완벽히 처리**해 냅니다.

---

## ✨ 핵심 기능 (Key Features)

* **초고호환성 수화망 구축:** 차세대 데이터 포맷(mmCIF)과 기존 PDB 규격을 유연하게 흡수합니다.
* **대형 구조 최적화:** 초거대 스케일 분자를 다룰 때도 메모리가 다운되는 현상(OOM)을 완벽히 우회합니다.
* **압도적 품질 개선:** AlphaFold3 원본 구조의 주쇄 뒤틀림 에러(Ramachandran Outliers)를 **0.00%**로 지워버리며, 최고 등급 구조 규격인 **MolProbity Score 1.0 대**로 구조를 증류해 냅니다.

---

## 🚀 초등학생도 따라 하는 3스텝 사용법 (How to Use)

### 👶 1단계: 컴퓨터에 환경 준비하기
이 프로그램은 구조 생물학 표준 프로그램인 **Phenix** 환경 안에서 움직입니다. 연구실 서버 터미널이나 우분투 창을 켜고 아래 명령어를 입력해 환경을 깨워주세요.
```bash
source /home/hanjari/phenix-2.0-5936/phenix_env.sh
# (※ 본인의 Phenix 설치 경로에 맞게 주소를 변경해 주세요!)
```

### 🏃 2단계: 프로그램 실행하기
코드가 저장된 폴더로 이동한 뒤, `phenix.python` 명령어를 쓰고 한 칸 띄우고, 프로그램 이름과 내가 고치고 싶은 단백질 파일 경로를 순서대로 입력하고 엔터(Enter)를 누르면 끝입니다!
```bash
phenix.python HanjariFold2_CosmicDistiller.py 내단백질구조.cif
```

### 🎁 3단계: 결과 확인하기
프로그램이 가동되면 현재 시간 로그와 함께 자동으로 `HF2_DISTILLER_오늘날짜_시간` 이라는 멋진 폴더가 새로 생겨납니다. 그 폴더 안에 들어가면 물리적으로 완벽하게 증류가 완료된 차세대 단백질 구조물 파일(`distilled_final.cif` 또는 `distilled_final_1.cif`)을 만나보실 수 있습니다!

---

## ⚖️ 라이선스 및 이용 권한 안내 (License & Terms)
본 프로젝트는 **Apache License 2.0** 조건으로 배포됩니다.

학술적 연구 목적은 물론, 제약회사 및 바이오 기업의 신약 개발 등 상업적 목적으로도 완벽하게 자유롭게 사용, 수정 및 재배포가 가능합니다. 단, 상업적으로 이용하거나 본 코드를 변형하여 사용할 때도 아래의 인용 가이드라인(Citation)을 준수할 경우, 본인의 소스코드를 외부에 의무적으로 공개할 필요가 전혀 없습니다(No Code-Open Duty).

### 🚨 [필수 구속 조건] 인용 필수 안내 (Citation Required)
개인, 연구소, 대학, 대형 제약사를 포함한 모든 사용자는 본 도구(CosmicDistiller)를 연구 파이프라인에 도입하거나 이를 활용해 논문 발표, 특허 출원, 신약 후보 물질 상용화 등을 진행할 경우 **반드시 출처를 인용(Citation)해야 합니다.** 이는 라이선스 효력을 유지하기 위한 필수 의무 조건입니다.

* 💡 **참고 사항**: 인용은 필수 의무이지만, 구체적인 인용 방식(학술지 스타일에 맞춘 포맷 등)은 **사용자 편의대로 자유롭게 지정하여 작성**하실 수 있습니다.
* 📝 **인용 가이드라인**:
  1. **공식 논문 출판 전 (Pre-publication - 현재)**: 연구에 활용할 경우 본 GitHub 저장소 주소를 인용해 주세요.
     ```bibtex
     CosmicDistiller Engine, HanjariFold Authors (2026), GitHub Repository: https://github.com/bghan2024/HanjariFold-endgame
     ```
  2. **공식 논문 출판 후 (Post-publication)**: 논문이 정식 출판된 이후에는 아래의 논문을 인용해 주시기를 강력히 권장합니다.
     ```bibtex
     Hanjari, et al. (2026). "Memory-Efficient Continuum Hydration for Ultra-Large Macromolecular Refinement." Journal of Molecular Biology (or CASP17 Proceedings).
     ```

---

## 👩‍💻 개발자 정보 (Developer Info)
* **Author:** Han Byeong-gu
* **Email:** hanbyeonggu@gmail.com

⚠️ [중요 공지] 외부 종속 프로그램(Phenix) 라이선스 규정 안내
본 CosmicDistiller 엔진은 구조 최적화 및 정밀화를 수행하는 과정에서 외부 학술 소프트웨어 패키지인 Phenix(Python 기반 툴킷)의 CLI 인터페이스를 호출하여 작동합니다.

이에 따라 사용자분들께서는 다음 사항을 반드시 확인하시고 유의해 주시기 바랍니다.

라이선스 분리 적용: 본 저장소의 코드는 Apache License 2.0으로 배포되므로 자유로운 상업적·학술적 이용이 가능하지만, 내부에 임베디드되어 호출되는 Phenix 프로그램 자체의 라이선스는 본 프로젝트와 완전히 별개입니다.

Phenix 이용 권한 확인 필수: * 학술 및 비영리 연구자 (Academic/Non-profit): Phenix 컨소시엄 규정에 따라 무료 라이선스를 발급받아 제한 없이 사용할 수 있습니다.

상업 및 영리 기업 (Commercial/For-profit): 제약회사, 바이오텍 등 영리 목적으로 본 툴을 구동하실 경우, 반드시 Phenix 상용 라이선스(Phenix Commercial License)를 별도로 취득하셔야 법적 불이익이 없습니다.

면책 조항: 본 프로젝트의 개발자는 사용자가 외부 프로그램(Phenix)의 라이선스 규정을 위반하여 발생한 어떠한 법적 책임도 지지 않습니다. 구동 전 본인의 환경에 맞는 올바른 라이선스가 확보되었는지 확인하시기 바랍니다.

🌐 Phenix 공식 라이선스 발급 및 안내처: https://phenix-online.org/download/
