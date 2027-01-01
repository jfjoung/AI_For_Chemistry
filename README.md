# 인공지능소재화학 (AI for Chemistry)

국민대학교 에너지반도체화학공학과 「인공지능소재화학」 2027학년도 1학기 수업 자료입니다. 담당 교수: **정준영**

화학 데이터를 직접 다루어 물성을 예측하는 모델을 만들고, 그 결과를 어디까지 믿을 수 있는지 판단하는 법을 배웁니다. 수업과 과제는 모두 Google Colab에서 합니다. 설치할 프로그램은 없습니다.

**바로 가기**: [학기의 목표](#학기의-목표) · [수업 노트북](#수업-노트북) · [과제 노트북](#과제-노트북) · [폴더](#폴더) · [자료 파일](#자료-파일) · [지난 강의](#지난-강의) · [문의](#문의)

## 학기의 목표

이 과목을 마친 학생은 다음을 할 수 있습니다.

1. Python, numpy, pandas, matplotlib로 쓰인 코드를 읽어 출력을 예측하고, 요구에 맞게 고친다.
2. AI가 쓴 코드와 설명을 실행 결과와 비교해 검증하고, 틀린 곳을 찾아 고친다.
3. 화학 데이터의 분포와 결함(결측, 중복, 이상치)을 조사하고, 어떻게 정리할지를 근거와 함께 정한다.
4. 분자와 결정을 컴퓨터가 다루는 표현(SMILES, descriptor, fingerprint, 조성 특성)으로 바꾸어 특성 표를 만든다.
5. k-nearest neighbors, linear regression, logistic regression, random forest, XGBoost가 어떤 식으로 예측하는지 설명하고, 팀 데이터에 학습시킨다.
6. 분할과 평가 지표가 타당한지 판단하고, 과적합과 데이터 누출을 가려낸다. 모델을 비교할 때 분할을 바꾼 흔들림을 함께 본다.
7. MLP의 순전파와 역전파를 식으로 계산하고 numpy로 확인한 뒤, PyTorch로 학습시켜 설정의 영향을 비교한다.
8. GNN, Transformer, Bayesian optimization이 무엇을 받아 무엇을 내놓는지를 식과 작은 예로 설명한다.
9. 팀 데이터셋에 대해 데이터를 읽는 데서 모델 비교와 오차 분석까지를 스스로 하고, 결과와 한계를 근거와 함께 발표한다.

모든 회차는 원리를 식으로 먼저 다루고 코드로 확인합니다. 수업은 공통 예제(용해도, ESOL)로 하고, 과제는 그 주의 내용을 자기 팀의 데이터에 적용합니다. 3–4명의 팀이 데이터셋 넷(Lipophilicity, Chromophore, tox21, MatDX) 가운데 하나를 맡아 15주에 발표합니다. 과제마다 자기 저장소의 `tools.py`에 부품을 하나씩 더하고, 14주에는 그 부품들을 차례로 불러 처음부터 끝까지 실행되는 노트북을 만듭니다.

## 수업 노트북

링크를 누르면 Colab에서 열립니다. 수업에서 직접 채우는 빈칸이 있습니다. Pre는 수업 전에 읽고 풀어 오는 자료입니다. 14주 첫 회차는 비어 있고, 15주는 최종 발표입니다.

| 주 | 회차 | 학생 | Pre |
|---|---|---|---|
| 1 | OT: 과목 안내, Colab, 데이터셋 4개 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/01-1_OT_first_run.ipynb) |  |
| 1 | Python 1: 변수, 자료형, 오류 읽기 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/01-2_P01_variables.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/01-2_P01_Pre.ipynb) · [PDF](2027_LectureNotes/pre/01-2_P01_Pre.pdf) |
| 2 | Python 2: 리스트, 문자열, 반복 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/02-1_P02_lists_loops.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/02-1_P02_Pre.ipynb) · [PDF](2027_LectureNotes/pre/02-1_P02_Pre.pdf) |
| 2 | Python 3: 조건, 딕셔너리 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/02-2_P03_if_dict.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/02-2_P03_Pre.ipynb) · [PDF](2027_LectureNotes/pre/02-2_P03_Pre.pdf) |
| 3 | Python 4: 함수 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/03-1_P04_functions.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/03-1_P04_Pre.ipynb) · [PDF](2027_LectureNotes/pre/03-1_P04_Pre.pdf) |
| 3 | Python 5: numpy 배열, scalar에서 tensor까지 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/03-2_P05_numpy.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/03-2_P05_Pre.ipynb) · [PDF](2027_LectureNotes/pre/03-2_P05_Pre.pdf) |
| 4 | Python 6: matplotlib로 그래프 그리기 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/04-1_P06_matplotlib.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/04-1_P06_Pre.ipynb) · [PDF](2027_LectureNotes/pre/04-1_P06_Pre.pdf) |
| 4 | 데이터 1: pandas | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/04-2_D01_pandas.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/04-2_D01_Pre.ipynb) · [PDF](2027_LectureNotes/pre/04-2_D01_Pre.pdf) |
| 5 | 데이터 2: RDKit과 특성 표 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/05-1_D02_rdkit.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/05-1_D02_Pre.ipynb) · [PDF](2027_LectureNotes/pre/05-1_D02_Pre.pdf) |
| 5 | ML 1: vector, 거리, kernel, k-nearest neighbors | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/05-2_L01_knn.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/05-2_L01_Pre.ipynb) · [PDF](2027_LectureNotes/pre/05-2_L01_Pre.pdf) |
| 6 | ML 2: linear regression, 과적합과 규제 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/06-1_L02_linear.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/06-1_L02_Pre.ipynb) · [PDF](2027_LectureNotes/pre/06-1_L02_Pre.pdf) |
| 6 | ML 3: logistic regression, entropy, cross entropy, KL divergence | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/06-2_L03_logistic.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/06-2_L03_Pre.ipynb) · [PDF](2027_LectureNotes/pre/06-2_L03_Pre.pdf) |
| 7 | ML 4: 평가와 분할 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/07-1_L04_evaluation.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/07-1_L04_Pre.ipynb) · [PDF](2027_LectureNotes/pre/07-1_L04_Pre.pdf) |
| 7 | ML 5: decision tree, random forest, XGBoost | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/07-2_L05_trees.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/07-2_L05_Pre.ipynb) · [PDF](2027_LectureNotes/pre/07-2_L05_Pre.pdf) |
| 8 | ML 6: PCA, t-SNE, k-means | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/08-1_L06_PCA_tSNE_kmeans.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/08-1_L06_Pre.ipynb) · [PDF](2027_LectureNotes/pre/08-1_L06_Pre.pdf) |
| 8 | 신경망 1: MLP 전체, 순전파, 활성화 함수 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/08-2_N01_MLP_forward.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/08-2_N01_Pre.ipynb) · [PDF](2027_LectureNotes/pre/08-2_N01_Pre.pdf) |
| 9 | 신경망 2: loss와 경사 하강법 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/09-1_N02_loss_gradient_descent.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/09-1_N02_Pre.ipynb) · [PDF](2027_LectureNotes/pre/09-1_N02_Pre.pdf) |
| 9 | 신경망 3: 역전파, numpy로 MLP | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/09-2_N03_backprop_numpy_MLP.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/09-2_N03_Pre.ipynb) · [PDF](2027_LectureNotes/pre/09-2_N03_Pre.pdf) |
| 10 | Python 7: 클래스 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/10-1_P07_class.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/10-1_P07_Pre.ipynb) · [PDF](2027_LectureNotes/pre/10-1_P07_Pre.pdf) |
| 10 | 신경망 4: PyTorch | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/10-2_N04_pytorch.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/10-2_N04_Pre.ipynb) · [PDF](2027_LectureNotes/pre/10-2_N04_Pre.pdf) |
| 11 | 신경망 5: 학습 루프와 optimizer | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/11-1_N05_training_loop.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/11-1_N05_Pre.ipynb) · [PDF](2027_LectureNotes/pre/11-1_N05_Pre.pdf) |
| 11 | 신경망 6: 규제와 하이퍼파라미터 | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/11-2_N06_regularization.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/11-2_N06_Pre.ipynb) · [PDF](2027_LectureNotes/pre/11-2_N06_Pre.pdf) |
| 12 | 신경망 7: 모델 비교, 오차 분석, embedding | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/12-1_N07_model_comparison.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/12-1_N07_Pre.ipynb) · [PDF](2027_LectureNotes/pre/12-1_N07_Pre.pdf) |
| 12 | GNN | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/12-2_G01_gnn.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/12-2_G01_Pre.ipynb) · [PDF](2027_LectureNotes/pre/12-2_G01_Pre.pdf) |
| 13 | Transformer | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/13-1_T01_transformer.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/13-1_T01_Pre.ipynb) · [PDF](2027_LectureNotes/pre/13-1_T01_Pre.pdf) |
| 13 | Bayesian optimization | [학생](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/13-2_B01_bo.ipynb) | [Pre](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/13-2_B01_Pre.ipynb) · [PDF](2027_LectureNotes/pre/13-2_B01_Pre.pdf) |
| 14 | 발표 준비 |  |  |

## 과제 노트북

과제는 주마다 하나이고 개인이 냅니다. 2주부터는 팀 데이터셋마다 노트북이 따로 있습니다. 자기 저장소에 올리고 eCampus에도 냅니다.

| 주 | 과제 | Colab |
|---|---|---|
| 1 | HW01: 첫 노트북, 변수와 출력 | [노트북](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/01-2_HW01.ipynb) |
| 2 | HW02: 팀 데이터를 리스트와 반복으로 살펴보기 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/02-2_HW02_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/02-2_HW02_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/02-2_HW02_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/02-2_HW02_MatDX.ipynb) |
| 3 | HW03: 함수와 numpy 배열 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/03-2_HW03_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/03-2_HW03_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/03-2_HW03_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/03-2_HW03_MatDX.ipynb) |
| 4 | HW04: 그림과 pandas, 데이터 정리 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/04-2_HW04_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/04-2_HW04_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/04-2_HW04_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/04-2_HW04_MatDX.ipynb) |
| 5 | HW05: 특성 표, k-nearest neighbors, 결과표 시작 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/05-2_HW05_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/05-2_HW05_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/05-2_HW05_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/05-2_HW05_MatDX.ipynb) |
| 6 | HW06: baseline, linear regression, ridge, logistic regression | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/06-2_HW06_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/06-2_HW06_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/06-2_HW06_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/06-2_HW06_MatDX.ipynb) |
| 7 | HW07: 평가와 분할, tree 모델 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/07-2_HW07_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/07-2_HW07_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/07-2_HW07_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/07-2_HW07_MatDX.ipynb) |
| 8 | HW08: 데이터의 지도(PCA, t-SNE), 순전파. 조는 서면 중간 점검 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/08-2_HW08_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/08-2_HW08_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/08-2_HW08_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/08-2_HW08_MatDX.ipynb) |
| 9 | HW09: gradient descent, 역전파 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/09-2_HW09_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/09-2_HW09_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/09-2_HW09_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/09-2_HW09_MatDX.ipynb) |
| 10 | HW10: 클래스, PyTorch | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/10-2_HW10_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/10-2_HW10_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/10-2_HW10_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/10-2_HW10_MatDX.ipynb) |
| 11 | HW11: 학습 루프, 규제 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/11-2_HW11_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/11-2_HW11_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/11-2_HW11_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/11-2_HW11_MatDX.ipynb) |
| 12 | HW12: 분할을 바꾼 모델 비교, 최종 모델의 오차 분석, embedding | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/12-2_HW12_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/12-2_HW12_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/12-2_HW12_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/12-2_HW12_MatDX.ipynb) |
| 13 | HW13: 학기 전체의 결과 그림, 발표 여덟 장의 계획표 | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/13-2_HW13_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/13-2_HW13_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/13-2_HW13_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/13-2_HW13_MatDX.ipynb) |
| 14 | HW14: 처음부터 끝까지 도는 노트북, README | [Lipophilicity](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/14-2_HW14_Lipophilicity.ipynb) · [Chromophore](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/14-2_HW14_Chromophore.ipynb) · [tox21](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/14-2_HW14_tox21.ipynb) · [MatDX](https://colab.research.google.com/github/jfjoung/AI_For_Chemistry/blob/main/2027_LectureNotes/notebooks/14-2_HW14_MatDX.ipynb) |

## 폴더

2027학년도 자료는 `2027_LectureNotes/`에 있습니다.

- `2027_LectureNotes/notebooks/`: 수업 노트북, Pre 노트북, 과제 노트북
- `2027_LectureNotes/pre/`: Pre 읽기 자료 (PDF)
- `2027_LectureNotes/data/`: 노트북에서 쓰는 자료 파일
- `2027_LectureNotes/roles.py`: 과제의 역할을 정해 주는 파일. 과제 노트북이 받아서 씁니다

노트북에 나오는 `docs/`, `handout/`의 파일과 중간 점검 양식은 수강생에게 수업에서 따로 나누어 주는 자료이고, 이 저장소에는 없습니다.

## 자료 파일

| 파일 | 내용 | 크기 |
|---|---|---|
| `ESOL.csv` | 유기 분자의 물에 대한 용해도(log mol/L). 수업의 공통 예제 | 1,128행 |
| `Lipophilicity.csv` | 유기 분자의 logD | 4,200행 |
| `DB_for_chromophore.csv` | 유기 분자의 최대 흡광 파장 (용매: CH2Cl2) | 2,479행 |
| `tox21_SR-ARE_SR-MMP.csv` | 유기 분자의 독성 시험 두 가지(SR-ARE, SR-MMP) 결과 | 6,970행 |
| `MatDX_EF_table.csv` | 무기 결정의 조성식, 공간군, formation energy (eV/atom), 결정 구조(격자 상수와 원자 자리) | 5,000행 |
| `electronegativity_pauling.csv` | 원소의 Pauling 전기음성도 (조성 특성에 쓴다) | 91행 |
| `BH_reaction0.csv` | Buchwald–Hartwig 반응의 조건과 수율 (Bayesian optimization 회차) | 790행 |
| `LKB_P.csv`, `LKB_P_dimer.csv` | phosphine ligand 348종의 계산 descriptor (ML 6의 Pd dimer 사례) | 348행, 66행 |
| `strawberry.png` | k-means로 색을 줄이는 예제의 그림 (ML 6) | |

### 자료의 출처

- `Lipophilicity.csv`, `tox21_SR-ARE_SR-MMP.csv`: Z. Wu, B. Ramsundar, E. N. Feinberg, J. Gomes, C. Geniesse, A. S. Pappu, K. Leswing, V. Pande, "MoleculeNet: a benchmark for molecular machine learning", *Chem. Sci.* **2018**, *9*, 513. https://doi.org/10.1039/C7SC02664A
  - tox21은 12개 시험 가운데 SR-ARE와 SR-MMP만 남기고, 염과 혼합물, 두 시험 모두 값이 없는 분자를 뺀 것입니다.
- `ESOL.csv`: J. S. Delaney, "ESOL: Estimating Aqueous Solubility Directly from Molecular Structure", *J. Chem. Inf. Comput. Sci.* **2004**, *44*, 1000. https://doi.org/10.1021/ci034243x
  - MoleculeNet이 나누어 주는 `delaney-processed.csv`와 같은 파일입니다.
- `DB_for_chromophore.csv`: J. F. Joung, M. Han, M. Jeong, S. Park, "Experimental database of optical properties of organic compounds", *Sci. Data* **2020**, *7*, 295. https://doi.org/10.1038/s41597-020-00634-8
  - 용매가 CH2Cl2인 자료의 최대 흡광 파장만 고른 것입니다.
- `MatDX_EF_table.csv`: *J. Mater. Inf.* **2025**, *5* (4), 54. https://doi.org/10.20517/jmi.2025.65
  - 원래 자료의 구조와 에너지 항목을 풀어 표로 만들고, 모델의 입력(`formula`, `space_group`), 출력(`formation_energy_per_atom`), 구조 그림에 쓰는 열(`a`–`gamma`, `frac_coords`)만 남긴 것입니다.
- `electronegativity_pauling.csv`: pymatgen 2026.10.24의 `Element.X`(Pauling 전기음성도) 값을 원자 번호 1–94에서 값이 있는 91개 원소에 대해 옮긴 것입니다. Pymatgen은 이 값을 원소 자료 표(CRC Handbook 등)에서 가져옵니다. S. P. Ong et al., *Comput. Mater. Sci.* **2013**, *68*, 314. https://doi.org/10.1016/j.commatsci.2012.10.028
- `BH_reaction0.csv`: D. T. Ahneman, J. G. Estrada, S. Lin, S. D. Dreher, A. G. Doyle, "Predicting reaction performance in C–N cross-coupling using machine learning", *Science* **2018**, *360*, 186. https://doi.org/10.1126/science.aar5169
- `LKB_P.csv`, `LKB_P_dimer.csv`: J. A. Hueffel et al., "Accelerated dinuclear palladium catalyst identification through unsupervised machine learning", *Science* **2021**, *374*, 1134. https://doi.org/10.1126/science.abj0999

## 지난 강의

| 연도 | 과목 | 담당 교수 | 자료 |
|---|---|---|---|
| 2026 | 인공지능화학 | 정준영, 전호제 | [2026_LectureNotes](2026_LectureNotes/README.md) |
| 2025 | 인공지능소재화학 | 정준영 | [2025_LectureNotes](2025_LectureNotes/notebooks/README.md) |

맨 위의 `data/`와 `img/`는 2025년과 2026년의 노트북이 쓰는 파일입니다.

## 문의

정준영 (Joonyoung F. Joung): [jjoung@kookmin.ac.kr](mailto:jjoung@kookmin.ac.kr)
