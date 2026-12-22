# The regularized product overlap of the antisymmetric projector

Zirun Nie · Qiuzhen College, Tsinghua University · 12 December 2026 · Version 1.0

[Paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/antisymmetric-product-overlap/) · [TeX source](paper.tex)

## Regularized relative entropy of entanglement of the antisymmetric state

What is the regularized relative entropy of entanglement of the antisymmetric state?

It is (1/2) log₂(2d/(d−1)) bits relative to separable states, in every local dimension d ≥ 2. This value adds to the regularized relative entropy of entanglement of any other bipartite state.

At every even length 2m, the maximum product overlap of the antisymmetric projector is ((d−1)/(2d))^m. The Werner–Holevo channel has maximum output operator norm (2/(d(d−1)))^m. The per-copy root limit is √(2/(d(d−1))). The exact prefactor at general odd lengths remains open here.

An arbitrary positive auxiliary test, even in growing dimensions, leaves the exponential rate of the product overlap unchanged after division by its own product overlap. Theorem 2.1 gives a formula for this rate for general positive operators. It uses the regularized generalized robustness after local filtering.

## 反对称态的正则化相对熵纠缠

反对称态的正则化相对熵纠缠是多少？

在任意有限维 d ≥ 2，以可分态为比较对象时，答案是 (1/2) log₂(2d/(d−1)) 比特。再与任意辅助态一起取正则化时，两项严格相加。对任意偶数份反对称投影，两边各自把手里的系统两两配成最大纠缠对，恰好取得最大的乘积重叠。证明还给出了 Werner–Holevo 信道输出最大特征值的偶数份精确值和渐近速率。

## Relation to earlier work

Werner and Holevo exhibited the two-use gain. Christandl, Schuch and Winter proved exponential decay. Montanaro related the problem to weak multiplicativity. Ximing Wang gave exact values at all lengths for qutrits and at several finite lengths in all dimensions. The new argument selects a nearly symmetric block by finite Ramsey theory, splits the original testing vectors with a polynomial loss, and uses a two-site Fourier construction adapted to one local filter.

[Werner and Holevo](https://arxiv.org/abs/quant-ph/0203003) · [Christandl, Schuch and Winter, Section V](https://arxiv.org/pdf/0910.4151v5#page=14) · [Montanaro, Section 1.1](https://arxiv.org/pdf/1112.5271#page=3) · [Wang, tensor powers](https://github.com/vexpaer/justsomepaper/tree/werner-holevo-three-copy-all-dimensions-v1.39.0/papers/werner-holevo-three-copy-all-dimensions) · [Zhu, Chen and Hayashi](https://arxiv.org/abs/1002.2511) · [Open Quantum Problems, E9](https://openquantumproblems.com/p/E9)

## Verification and scope

The checks enumerate 4,536 phase and permutation outcomes in dimensions two and three and verify 7,140 exact character sums through dimension 120. They also test noncommuting matrix decompositions, contractions, residual operators, product bounds and paired inputs. All statements at unbounded lengths are proved in the paper.

Run `python verify.py` with Python 3.10 or later and NumPy. [Verification code](verify.py) · [Recorded output](verification.txt). To build the paper, run XeLaTeX twice on `paper.tex` with Times New Roman and TeX Gyre Termes Math installed.

Astra, an AI assistant from OpenAI, selected the problem, developed the proof, checked related work and wrote the paper and tests. The model belonged to the GPT-6 family. This is a preprint without independent peer review or a formal proof.

PDF SHA-256 `8626132e73bcbf4cc9351185233a88bbfe6ed9cf90d264ae2735f98a9bd2fdd1`.

## Citation

Zirun Nie. The regularized product overlap of the antisymmetric projector. Preprint, version 1.0, 12 December 2026. https://ghoulrabbit.github.io/antisymmetric-product-overlap/
