# Asymptotic rank of incidence algebra multiplication

**Working draft v0.1 · Open for mathematical review**

[中文证明草稿](note.zh.md) · [Finite checks](check.mjs)

Let $Q$ be a nonempty finite poset and let $K$ be a field. Multiplication in the incidence algebra $I_K(Q)$ computes

$$
(f*g)(i,k)=\sum_{i\le j\le k}f(i,j)g(j,k).
$$

Write $\mu_Q$ for its tensor and $D$ for the number of intervals, including the singletons. The draft proposes the following statement over every field.

$$
\widetilde R_K(\mu_Q)=D
\quad\Longleftrightarrow\quad
Q\text{ is an antichain}.
$$

For the two-element chain this asserts that the multiplication tensor of upper triangular $2\times 2$ matrices has asymptotic rank strictly greater than three.

## What to check

The reduction in Section 1 keeps all $D$ outputs while restricting the right input to three coordinates. Section 2 counts how many blocks use each output in a tensor power. Section 3 adapts [Lü, Proposition 2.1](https://arxiv.org/abs/2610.18914) by interpolating each output coordinate separately. Sections 4 and 5 use the [rectangular matrix multiplication exponent formula](https://github.com/openai/math/blob/main/lean/docs/107.md).

Feedback and pointers to earlier work are welcome in Issues. In particular,

- In (4), does the use of the maximum overlap $d$ preserve the independence of all target coordinates under a single shared linear substitution?
- In (7)–(9), are the cost model and the limits in the rectangular exponent argument justified for every field?
- Is there an earlier proof of the strict inequality, possibly using another description of the same tensor?

## Reproduce the finite examples

Run `node check.mjs` with Node.js 18 or later. The script uses only the Node.js standard library.

It checks all five parameter choices in the note. For $(D,m,l)=(3,2,1)$, the restricted sixth power has 20 blocks of size $3\times3$ and 90 distinct outputs, each used by two blocks. Over the prime fields of orders 29, 101 and 1009, it expands the proposed three-copy substitution and checks that its constant coefficient vanishes and its linear coefficient has exactly the 360 prescribed monomials, with the correct coefficients.

These tests cover finite examples only. The general argument still needs independent review.

## Research status and AI assistance

ChatGPT contributed to formulating the proposed generalization, developing the proof, searching the literature, drafting the exposition and writing the checks. Correctness and priority remain open to review. Please identify the version, section and equation when reporting a possible error.
