"""Confusion matrices for the injection assessment: training (1 Dec, where the OA cut was set) and
test (16 Dec, thresholds frozen; trials with macrobubbles in more than 5% of
samples are unverified, and the 16:15 deliberate bubble test is added as its own row). Uses the trials, features and cut points of
fig_threshold_validation.py. Writes results/fig_confusion.png.
    python results/fig_confusion.py"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
src = (HERE / "fig_threshold_validation.py").read_text(encoding="utf-8")
exec(compile(src[:src.index("fig, ax = plt.subplots")], str(HERE / "fig_threshold_validation.py"), "exec"))

import injection_analysis as ia  # noqa: E402


def bubble_flag(name):
    """Health check: macrobubbles (both directions) in more than 5% of either cell's samples."""
    inp = ia.read_trace_inputs(str(DATA / name))
    t = ia.read_trace(str(DATA / name))[0]
    rate = (len(t) - 1) / (t[-1] - t[0])
    fr = [ia.remove_bubbles(ia.median_filter(list(inp[c]), 2 * round(ia.MEDIAN_S * rate / 2) + 1), rate,
                            both=True)[1] for c in ("ads_A1_V", "ads_A0_V")]
    return max(fr) > 0.05


def assess(d):
    return "unverified" if d.get("bubbles") else verdict(d, f_fit, m_fit)


# the deliberate bubble test (16:15): health monitoring should withhold the verdict
FAULT = "A1_inject_unknownmLdye_aim-injecting_just_bubbles_20261216-161550.csv"
fault = feats(str(DATA / FAULT))
fault.update(truth="fault", x=fault["oa"] / expert["oa"], y=fault["ica"] / expert["ica"])
for d, name in zip(test + [fault], TEST_FILES + [FAULT]):
    d["bubbles"] = bubble_flag(name)
test_all = test + [fault]

ROWS = {"good": "Good", "bad": "Bad", "fault": "Unverified"}
COLS = {"good": "Pass", "bad": "Fail", "unverified": "Unverified"}
RIGHT = {("good", "good"), ("bad", "bad"), ("fault", "unverified")}
# Health checks seen live in the GUI on 16 Dec but not saved (the laptop died while recording):
# OA cell unplugged twice and pump off once, all three shown as unverified. Drawn as "+3*".
LIVE = {("fault", "unverified"): 3}
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [2, 3]})
for ax, (title, ts, rows, cols) in zip(axs, (
        ("(a) Training: 1 December", train, ("good", "bad"), ("good", "bad")),
        ("(b) Test: 16 December", test_all, ("good", "bad", "fault"), ("good", "bad", "unverified")))):
    cm = np.array([[sum(1 for d in ts if d["truth"] == r and assess(d) == c) for c in cols] for r in rows])
    ok = np.array([[(r, c) in RIGHT for c in cols] for r in rows], float)
    ax.imshow(ok, cmap=matplotlib.colors.ListedColormap(["#F3D3C6", "#D6E6C2"]), vmin=0, vmax=1)
    live = np.array([[LIVE.get((r, c), 0) if ts is test_all else 0 for c in cols] for r in rows])
    for i in range(len(rows)):
        for j in range(len(cols)):
            txt = f"{cm[i, j]} + {live[i, j]}*" if live[i, j] else str(cm[i, j])
            ax.text(j, i, txt, ha="center", va="center", fontsize=22 if not live[i, j] else 18)
    ax.set_xticks(range(len(cols)), [COLS[c] for c in cols])
    ax.set_yticks(range(len(rows)), [ROWS[r] for r in rows])
    ax.set_xlabel("Assessment")
    ax.set_ylabel("True injection")
    ax.tick_params(length=0)
    cm = cm + live
    n, right = cm.sum(), int((cm * ok).sum())
    ax.set_title(f"{title} (n = {n})\n{right}/{n} correct", fontsize=10)
    print(title, cm.tolist())
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.text(0.99, 0.015, "* Seen live in the GUI (OA cell unplugged twice, pump off once); recordings not saved.",
         ha="right", fontsize=9)
fig.savefig(HERE / "fig_confusion.png")
print("wrote results/fig_confusion.png")
