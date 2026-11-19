// #import "@preview/elsearticle:3.1.0": *
#set document(
    title: "Avalanche Progress Report 7",
    author: "Soroush Seirani G.",
    date: datetime.today()
)
#align(center)[
    #title()
    #context document.author.join("")
    #context document.date.display()
]


// #show(elsearticle(title: "Avalanche Progress Report 7",
    // author: "Soroush Seirani G."))
// #show title: set align(center)
// #show: elsearticle.with(
    // title: "Avalanche Progress Report 7",
    // date: none,
    // format: "preprint"
// )
#show title: set align(center)
= Overview
- Implemented transformation rules: $P(x[i]) = y[i] arrow.r P(x[i] N^(-D))= y[i] dot x^(tau)[i]$.
- Compared visual fit for by varying $R$ for constant $tau,D$ and two $N$.
- Wrote an optimization framework that calculated PDFs and used MSE to find a good fit instead of relying on visual estimates.
- Used the numerical $R(N)$ results from the previous step, tried to fit an analytical expression to $R(N)$.

= Transformation Rules
As stated in the overview, we transform the numerically obtained probability density functions as follows:
$
    P(x[i]) = y[i] arrow.r P(x[i] N^(-D))= y[i] dot x^(tau)[i]
$

Assuming the analytic form of function $P(k)$ is:
$
    P(k) = k^(-gamma) F(1/N^D)
$

By applying the transformation we'll get:
$
    P(k N^(-D)) &= k^(-gamma) F(1/N^D) k^(tau)
    \
    P(s) &= (s N^D)^(tau-gamma) F(1/N^D)
$

For equal $gamma$ and $tau$ we'll have:
$
    P(k) = F(1/N^D)
$

Which is a constant in $k$ and only depends on $N$ and $D$.

// $
//     P(k N^(-D)) = k^(tau-gamma) F
//     \
//     P(s) = (s N^D)^(tau-gamma) F
// $

= Visual Fit
Wrote an interactive plotting module which provided an interface to see how the distributions transform in real time. It's available in `src/vislib.jl`.

= Optimization
== Error Calculation

