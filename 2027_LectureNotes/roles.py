# roles.py: 과제의 역할 로테이션. 과제 노트북에서 !wget으로 받아 씁니다.
# 쓰는 법:  import roles ; ROLE = roles.show(7, 3, 2)   # 7주, 세 명 팀, 2번

WORK = {
    "A": ("데이터와 표현", "학기 목표 3, 4"),
    "B": ("모델", "학기 목표 5, 7"),
    "C": ("평가와 한계", "학기 목표 6, 9"),
    "D": ("검증", "학기 목표 2"),
}

TOPIC = {
    (5, "A"): "두 표현이 고른 이웃의 차이",
    (5, "B"): "k를 바꿀 때의 점수 곡선",
    (5, "C"): "baseline 대비와 k를 고른 방법의 공정함",
    (6, "A"): "가중치 부호가 화학으로 말이 되는가",
    (6, "B"): "ridge의 alpha와 과적합",
    (6, "C"): "정확도의 한계와 cross entropy",
    (7, "A"): "forest가 중요하게 본 특성",
    (7, "B"): "tree의 깊이, random forest와 XGBoost",
    (7, "C"): "cross validation의 평균과 흔들림",
    (8, "A"): "cluster에 모인 분자의 공통점",
    (8, "B"): "학습하지 않은 MLP의 순전파",
    (8, "C"): "지도가 이웃을 얼마나 지키는가",
    (9, "A"): "고른 특성과 가중치의 부호",
    (9, "B"): "학습률과 뉴런 수",
    (9, "C"): "과적합과 결과표의 믿을 자리",
    (10, "A"): "tensor의 dtype과 shape",
    (10, "B"): "class와 함수의 대응",
    (10, "C"): "autograd가 맞다는 것의 뜻",
    (11, "A"): "Dataset과 fit set에서만 하는 표준화",
    (11, "B"): "optimizer와 batch 크기",
    (11, "C"): "early stopping과 시험용 한 번",
    (12, "A"): "크게 틀린 다섯과 적용 범위",
    (12, "B"): "네 모델의 비교와 GCN",
    (12, "C"): "차이가 표준오차의 몇 배인가",
    (13, "A"): "token과 attention이 보는 곳",
    (13, "B"): "Transformer와 획득 함수의 beta",
    (13, "C"): "Bayesian optimization과 무작위",
}


def role_of(week, size, seat):
    letters = "ABC" if size == 3 else "ABCD"
    return letters[(seat - 1 + (week - 5)) % len(letters)]


def show(week, size, seat):
    """이번 주 내 역할을 출력하고, 역할 글자를 돌려줍니다."""
    for name, value in (("TEAM_SIZE", size), ("MEMBER_NO", seat)):
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError(
                "%s에는 숫자를 적습니다. A, B, C는 역할의 이름이고 여기에 적는 것이 아닙니다. "
                "TEAM_SIZE는 팀 인원(3 또는 4), MEMBER_NO는 팀에서 정한 내 번호입니다. "
                "지금 적힌 것: %r" % (name, value))
    if size not in (3, 4):
        raise ValueError("size는 3 또는 4입니다. 팀 인원을 적습니다.")
    if not 1 <= seat <= size:
        raise ValueError("seat는 1부터 %d 사이입니다. 팀에서 정한 내 번호를 적습니다." % size)
    if not 5 <= week <= 13:
        raise ValueError("week는 5부터 13 사이입니다.")
    global _WEEK
    _WEEK = week
    role = role_of(week, size, seat)
    what, ilo = WORK[role]
    print("%d주 | %d명 팀의 %d번 | 내 역할 [%s] %s (%s)" % (week, size, seat, role, what, ilo))
    if role == "D":
        print("  (a) 문제를 끝까지 푼다")
        print("  (d) [A] [B] [C] 세 칸의 검증 셀을 모두 채운다")
        print("  (b)와 (c)는 비웁니다")
    else:
        print("  이번 주 [%s]가 보는 것: %s" % (role, TOPIC[(week, role)]))
        print("  (a) 문제를 끝까지 푼다")
        print("  (b) [%s] 칸의 해석 질문에 숫자를 들어 답한다" % role)
        print("  (c) [%s] 칸의 설정을 바꿔 한 번 더 돌린다" % role)
        print("  (d) [%s] 칸의 검증 셀을 채운다 (팀이 4명이면 D가 한다)" % role)
    return role


_WEEK = None


def mine(role, which):
    """(b)와 (c)는 그 역할을 맡은 사람만 합니다."""
    return role == which


def verify(role, which):
    """(d)는 3인 팀이면 그 역할을 맡은 사람이, 4인 팀이면 D가 합니다."""
    return role == which or role == "D"


def check(role):
    """제출 전 점검을 출력합니다."""
    week = _WEEK if _WEEK else 0
    print("내 역할: [%s]" % role)
    print()
    print("채운 것")
    print("  [ ] (a) 문제 1부터 끝까지 오류 없이 실행된다")
    if role == "D":
        print("  [ ] (d) [A] [B] [C] 세 칸의 검증 셀을 돌리고, 두 값을 대조한 글을 적었다")
        print("  [ ] (b)와 (c)는 비워 두었다")
    else:
        print("  [ ] (b) [%s] 칸의 해석 질문에 숫자를 들어 답했다" % role)
        print("  [ ] (c) [%s] 칸의 설정을 바꿔 돌리고, 무엇이 달라졌는지 적었다" % role)
        print("  [ ] (d) [%s] 칸의 검증 셀을 채웠다 (팀이 4명이면 비워 둔다)" % role)
    print("  [ ] AI 사용 기록과 돌아보기를 적었다")
    print()
    print("내 저장소에 올린 것")
    print("  [ ] 런타임 → 다시 시작 및 모두 실행으로 처음부터 끝까지 돌렸다")
    print("  [ ] 파일 → GitHub에 사본 저장으로 notebooks/hw%02d.ipynb에 올렸다" % week)
    print("  [ ] 왼쪽 폴더 단추에서 tools.py와 이번 주에 만든 파일을 내려받아 저장소에 올렸다")
    print("  [ ] README의 '한 것' 아래에 이번 주 한 줄을 적었다")
    print("  [ ] 같은 .ipynb를 eCampus에도 냈다")


def table(size):
    """로테이션 표를 출력합니다. 교수자와 팀장이 봅니다."""
    print("| 주 | " + " | ".join("%d번" % s for s in range(1, size + 1)) + " |")
    for week in range(5, 14):
        print("| %d주 | " % week + " | ".join(role_of(week, size, s) for s in range(1, size + 1)) + " |")


SLIDES = {
    4: ["hw04_fig1.png", "hw04_fig2.png", "hw04_fig3.png"],
    5: ["hw05_fig1.png", "hw05_fig2.png"],
    6: ["hw06_fig1.png"],
    7: ["hw07_fig1.png", "hw07_fig2.png", "results/results.csv"],
    8: ["hw08_fig1.png", "hw08_fig2.png"],
    9: ["hw09_fig1.png"],
    11: ["hw11_fig1.png", "hw11_fig2.png"],
    12: ["hw12_fig1.png", "hw12_fig2.png", "results/compare_hw12.csv", "results/errors_hw12.csv"],
    13: ["hw13_fig1.png", "results/slide_plan.csv"],
    14: ["final_fig1.png", "results/final_table.csv", "results/final_errors.csv"],
}

SLIDE_USE = {
    "hw04_fig1.png": "데이터: 목표값의 분포",
    "hw04_fig2.png": "데이터: 특성과 목표값의 관계",
    "hw04_fig3.png": "데이터: 정리 전과 후",
    "hw05_fig1.png": "표현과 모델: 이웃의 수에 따른 점수",
    "hw05_fig2.png": "표현과 모델: 표현 셋을 같은 조건에서 비교",
    "hw06_fig1.png": "표현과 모델: 규제의 세기에 따른 점수",
    "hw07_fig1.png": "평가: 모델마다 cross validation 평균과 흔들림",
    "hw07_fig2.png": "평가: 예측값 대 실제값",
    "hw08_fig1.png": "데이터: 데이터의 지도",
    "hw08_fig2.png": "데이터: 무리마다의 목표값",
    "hw09_fig1.png": "표현과 모델: 학습이 되는 과정",
    "hw11_fig1.png": "표현과 모델: optimizer와 batch에 따른 학습 곡선",
    "hw11_fig2.png": "평가: early stopping",
    "hw12_fig1.png": "해석과 한계: 모델이 배운 공간",
    "hw12_fig2.png": "해석과 한계: 무리마다의 오차와 치우침",
    "hw13_fig1.png": "평가: 학기 전체의 모델 비교",
    "results/slide_plan.csv": "발표 여덟 장의 계획표",
    "final_fig1.png": "평가: 최종 모델 비교",
    "results/results.csv": "평가: 모든 모델의 숫자",
    "results/compare_hw12.csv": "평가: 분할마다의 점수",
    "results/errors_hw12.csv": "해석과 한계: 크게 틀린 다섯",
    "results/final_table.csv": "평가: 발표에 올릴 표",
    "results/final_errors.csv": "해석과 한계: 최종 오차 표",
}


def slides_check(upto=14):
    """발표에 필요한 파일과, 지금 이 노트북 폴더에 있는 것을 보여 줍니다."""
    import os
    here, missing = [], []
    for week in sorted(SLIDES):
        if week > upto:
            continue
        for name in SLIDES[week]:
            (here if os.path.exists(name) else missing).append((week, name))
    print("발표에 쓰는 파일 (%d주까지)" % upto)
    print()
    print("이 폴더에 있는 것")
    for week, name in here:
        print("  [o] %d주 %s — %s" % (week, name, SLIDE_USE.get(name, "")))
    if not here:
        print("  없음")
    print()
    print("이 폴더에는 없는 것 (지난 주에 만든 것은 내 저장소에서 확인합니다)")
    for week, name in missing:
        print("  [ ] %d주 %s — %s" % (week, name, SLIDE_USE.get(name, "")))
    if not missing:
        print("  없음")


# ---- 결정 구조 그림 (MatDX) ----
# 원소마다의 색과 크기. 그림을 꾸미는 부분이라 학생이 몰라도 됩니다.
_COLOR = {"H": "#FFFFFF", "C": "#404040", "N": "#3050F8", "O": "#FF0D0D", "F": "#90E050",
          "Na": "#AB5CF2", "Mg": "#8AFF00", "Al": "#BFA6A6", "Si": "#F0C8A0", "P": "#FF8000",
          "S": "#FFFF30", "Cl": "#1FF01F", "K": "#8F40D4", "Ca": "#3DFF00", "Ti": "#BFC2C7",
          "V": "#A6A6AB", "Cr": "#8A99C7", "Mn": "#9C7AC7", "Fe": "#E06633", "Co": "#F090A0",
          "Ni": "#50D050", "Cu": "#C88033", "Zn": "#7D80B0", "Ga": "#C28F8F", "Ge": "#668F8F",
          "As": "#BD80E3", "Se": "#FFA100", "Br": "#A62929", "Sr": "#00FF00", "Y": "#94FFFF",
          "Zr": "#94E0E0", "Nb": "#73C2C9", "Mo": "#54B5B5", "Ru": "#248F8F", "Rh": "#0A7D8C",
          "Pd": "#006985", "Ag": "#C0C0C0", "Cd": "#FFD98F", "In": "#A67573", "Sn": "#668080",
          "Sb": "#9E63B5", "Te": "#D47A00", "I": "#940094", "Ba": "#00C900", "La": "#70D4FF",
          "Hf": "#4DC2FF", "Ta": "#4DA6FF", "W": "#2194D6", "Re": "#267DAB", "Os": "#266696",
          "Ir": "#175487", "Pt": "#D0D0E0", "Au": "#FFD123", "Pb": "#575961", "Bi": "#9E4FB5"}
_RADIUS = {"H": 0.31, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
           "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
           "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39,
           "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20,
           "As": 1.19, "Se": 1.20, "Br": 1.20, "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75,
           "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45,
           "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Cs": 2.44,
           "Ba": 2.15, "La": 2.07, "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44,
           "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48}


def _color(el):
    return _COLOR.get(el, "#B0B0B0")


def _radius(el):
    return _RADIUS.get(el, 1.3)


def _cell_edges(cell):
    """격자 벡터 셋에서 평행육면체의 모서리 열두 개를 돌려줍니다."""
    import itertools
    import numpy as np
    cell = np.asarray(cell, dtype=float)
    keys = list(itertools.product([0, 1], repeat=3))
    corners = {k: np.array(k) @ cell for k in keys}
    edges = []
    for p, q in itertools.combinations(keys, 2):
        if sum(abs(p[i] - q[i]) for i in range(3)) == 1:
            edges.append((corners[p], corners[q]))
    return edges


def to_xyz(elements, coords):
    """원소 이름과 좌표를 xyz 글로 바꿉니다."""
    lines = ["%d" % len(elements), ""]
    for el, xyz in zip(elements, coords):
        lines.append("%s %.4f %.4f %.4f" % (el, xyz[0], xyz[1], xyz[2]))
    return "\n".join(lines)


def view_structure(elements, coords, cell=None, title="", size=(420, 380)):
    """마우스로 돌려 보는 3차원 그림을 띄웁니다. Colab에서 됩니다."""
    try:
        import py3Dmol
    except ImportError:
        print("py3Dmol이 없습니다. 위 칸에서 !pip install -q py3Dmol을 먼저 실행합니다.")
        return None
    view = py3Dmol.view(width=size[0], height=size[1])
    view.addModel(to_xyz(elements, coords), "xyz")
    view.setStyle({"sphere": {"scale": 0.32}, "stick": {"radius": 0.1}})
    if cell is not None:
        for p, q in _cell_edges(cell):
            view.addLine({"start": {"x": float(p[0]), "y": float(p[1]), "z": float(p[2])},
                          "end": {"x": float(q[0]), "y": float(q[1]), "z": float(q[2])},
                          "color": "black"})
    view.zoomTo()
    if title:
        print(title)
    return view.show()


def draw_projections(elements, coords, cell=None, title="", path=None):
    """xy, yz, zx 세 평면에서 본 그림을 그립니다. 발표 자료에 넣는 그림입니다."""
    import numpy as np
    import matplotlib.pyplot as plt
    coords = np.asarray(coords, dtype=float)
    planes = [(0, 1, "x", "y"), (1, 2, "y", "z"), (2, 0, "z", "x")]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6))
    for ax, (i, j, xlab, ylab) in zip(axes, planes):
        if cell is not None:
            for p, q in _cell_edges(cell):
                ax.plot([p[i], q[i]], [p[j], q[j]], color="#999999", linewidth=0.9, zorder=1)
        for el in dict.fromkeys(elements):
            pick = np.array([e == el for e in elements])
            ax.scatter(coords[pick, i], coords[pick, j], s=160 * _radius(el) ** 2,
                       color=_color(el), edgecolor="black", linewidth=0.6, zorder=2)
        ax.set_xlabel("%s (A)" % xlab)
        ax.set_ylabel("%s (A)" % ylab)
        ax.set_aspect("equal", adjustable="datalim")
    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=7, markerfacecolor=_color(el),
                          markeredgecolor="black", markeredgewidth=0.6, label=el)
               for el in dict.fromkeys(elements)]
    axes[0].legend(handles=handles, loc="upper left", fontsize=8, frameon=False)
    if title:
        fig.suptitle(title + "  primitive cell")
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.show()


# ---- 특성 고르기 (5주) ----
# 특성의 후보를 잔뜩 만들어 목표값과의 상관을 재는 부분입니다.
# 학생이 몰라도 되는 부분이라 여기에 두었습니다.

_SKIP = ("Ipc", "BCUT2D", "MaxPartialCharge", "MinPartialCharge",
         "MaxAbsPartialCharge", "MinAbsPartialCharge")


def _mol_pool(smiles):
    """RDKit의 descriptor를 모두 계산합니다. (이름 목록, 표)를 돌려줍니다."""
    import numpy as np
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    RDLogger.DisableLog("rdApp.*")
    funcs = [(n, f) for n, f in Descriptors._descList
             if not any(n.startswith(k) for k in _SKIP)]
    rows = []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        row = []
        for _, f in funcs:
            try:
                v = float(f(m))
            except Exception:
                v = np.nan
            row.append(v)
        rows.append(row)
    return [n for n, _ in funcs], np.array(rows)


def _comp_pool(formulas):
    """조성식에서 원소 성질의 평균, 최대, 최소, 폭, 흩어짐을 만듭니다."""
    import re as _re
    import numpy as np
    import pandas as pd
    t = pd.read_csv("electronegativity_pauling.csv")
    en = dict(zip(t["element"], t["pauling"]))
    zn = dict(zip(t["element"], t["Z"]))
    names = []
    for prop in ("EN", "Z"):
        names += [prop + "_" + k for k in ("mean", "max", "min", "range", "std")]
    names += ["n_elements", "n_atoms", "frac_max", "frac_min"]
    rows = []
    for f in formulas:
        counts = {}
        for el, n in _re.findall(r"([A-Z][a-z]?)(\d*)", f):
            if el:
                counts[el] = counts.get(el, 0) + (int(n) if n else 1)
        total = sum(counts.values())
        frac = np.array([counts[el] / total for el in counts])
        row = []
        for table in (en, zn):
            v = np.array([table.get(el, np.nan) for el in counts])
            mean = float((frac * v).sum())
            row += [mean, float(np.nanmax(v)), float(np.nanmin(v)),
                    float(np.nanmax(v) - np.nanmin(v)),
                    float(np.sqrt((frac * (v - mean) ** 2).sum()))]
        row += [len(counts), total, float(frac.max()), float(frac.min())]
        rows.append(row)
    return names, np.array(rows)


def _pool(keys, kind):
    if kind == "molecule":
        return _mol_pool(keys)
    if kind == "composition":
        return _comp_pool(keys)
    raise ValueError("kind는 'molecule' 또는 'composition'입니다")


def rank_features(keys, y, kind="molecule", top=15, sample=1200, seed=0):
    """특성 후보를 모두 만들어 목표값과의 상관이 센 것부터 보여 줍니다.

    keys: SMILES 목록(kind='molecule') 또는 조성식 목록(kind='composition')
    순위는 표본 sample개로 매깁니다. 고른 특성의 값은 feature_table로 모든 줄에서 다시 구합니다.
    돌려주는 것: 상관이 센 것부터의 이름 목록
    """
    import numpy as np
    keys = list(keys)
    y = np.asarray(y, dtype=float)
    rng = np.random.default_rng(seed)
    if sample and len(keys) > sample:
        idx = rng.choice(len(keys), sample, replace=False)
    else:
        idx = np.arange(len(keys))
    names, A = _pool([keys[i] for i in idx], kind)
    t = y[idx]
    out = []
    for j, name in enumerate(names):
        col = A[:, j]
        good = np.isfinite(col) & np.isfinite(t)
        if good.sum() < 30 or np.std(col[good]) == 0:
            continue
        r = float(np.corrcoef(col[good], t[good])[0, 1])
        if np.isfinite(r):
            out.append((abs(r), r, name))
    out.sort(reverse=True)
    print("특성 후보 %d개 가운데 목표값과 가장 세게 움직이는 %d개 (표본 %d줄)"
          % (len(names), min(top, len(out)), len(idx)))
    print()
    print("  %-28s %8s" % ("이름", "상관계수"))
    for _, r, name in out[:top]:
        print("  %-28s %8.3f" % (name, r))
    print()
    print("상관이 0에 가까워도 다른 특성과 함께 쓰면 도움이 되는 것이 있습니다.")
    print("화학으로 말이 되는 것을 고릅니다.")
    return [name for _, _, name in out]


def feature_table(keys, names, kind="molecule"):
    """고른 이름의 특성만 모든 줄에서 구해 표로 돌려줍니다."""
    import numpy as np
    all_names, A = _pool(list(keys), kind)
    missing = [n for n in names if n not in all_names]
    if missing:
        raise ValueError("이런 이름은 없습니다: " + ", ".join(missing))
    cols = [all_names.index(n) for n in names]
    X = A[:, cols]
    bad = ~np.isfinite(X)
    if bad.any():
        X = np.where(bad, np.nanmean(np.where(bad, np.nan, X), axis=0), X)
        print("빈 값 %d개를 그 열의 평균으로 채웠습니다." % bad.sum())
    return X
