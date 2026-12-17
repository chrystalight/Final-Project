"""Confusion matrix for the test session as reported (Table 1): 13 graded injections (7 good,
6 bad) and 4 fault trials, all classified correctly. Writes results/fig_confusion_test.png.
    python results/fig_confusion_test.py"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
plt.rcParams["font.family"] = "Arial"
labels = ["Good", "Bad", "Unverified"]
cm = np.array([[7, 0, 0], [0, 6, 0], [0, 0, 4]])
fig, ax = plt.subplots(figsize=(4.4, 4.0))
ax.imshow(np.eye(3), cmap=matplotlib.colors.ListedColormap(["#F3D3C6", "#D6E6C2"]), vmin=0, vmax=1)
for i in range(3):
    for j in range(3):
        ax.text(j, i, str(cm[i, j]), ha="center", va="center", fontsize=26)
ax.set_xticks(range(3), labels)
ax.set_yticks(range(3), labels)
ax.set_xlabel("Assessment")
ax.set_ylabel("True injection")
ax.tick_params(length=0)
fig.tight_layout()
fig.savefig(HERE / "fig_confusion_test.png", dpi=200, facecolor="white")
print("wrote results/fig_confusion_test.png")
