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
#show title: set align(center)

= Overview
- Implemented transformation rules: $P(x[i]) = y[i] arrow.r P(x[i] N^(-D))= y[i] dot x^(tau)[i]$.
- Compared visual fit for by varying $R$ for constant $tau,D$ and two $N$.
- Wrote an optimization framework that calculated PDFs and used MSE to find a good fit instead of relying on visual estimates.
- Used the numerical $R(N)$ results from the previous step, tried to fit an analytical expression to $R(N)$.

= Transformation Rules
As stated in the overview, we the numerically obtained probability density functions as follows:
$
    (x[i], y[i]) -> (x[i]/N^D, x^tau [i] y[i])
$

From what I've gathered, this is due to the finite-size scaling hypothesis:
$
    P_N (k) = A k^(-gamma) F(k/N^D)
$

The PDF has cut-off expected at:
$
    k_c tilde N^D
$

This implies the distribution behaves like a power law for $k << N^D$. Let us rewrite the finite-size scaling hypothesis to arrive at our transformation:
$
    u=k/N^D\
    Q_N (u) = k^tau P_N (k) = k^(tau-gamma) A F(k/N^D)
$

For $gamma=tau$:
$
    Q_N (u) = A F(u)
$

Thus if we find the correct value of $gamma$ we will have basically obtained $F(u)$.

= Visual Fit
Wrote an interactive plotting module which provided an interface to see how the distributions transform in real time. It's available in `src/vislib.jl`.

= Optimization
== Error Calculation

After transforming the distributions, we move to the log-space to
calculate the MSE (Mean Squared Error). The reason is that the scale
of our PDF grows drastically as $k$ changes. We need to calculate MSE
in the log-space to keep the effect of points on the error relatively
equal. The original error is:

$
    text("MSE") = sum_i (f(x[i]) - y[i])^2
$

To keep the scale consistent, we use the logarithm of their proportion:
$
    text("MSE")_text("log") &= sum_i log^2(f(x[i])/y[i])\
        &= sum_i (log(f(x[i])) - log(y[i]))^2
$

Which corresponds to a normal MSE in the log-space.

Now we move onto the next problem. Our numerically calculated PDF is
only obtained in discrete intervals which aren't necessarily equal in
two different PDFs. In other words, $x[i]$s and $ x'[i]$s aren't
equal. To resolve this issue, we again move to the log-space and fit a
linear interpolation scheme on our data. The linear interpolation
isn't a valid approximation in the original space but it seems to be
applicable in the log-space.

== Optimization Framework

It's important to put bounds on $R$ as simulating large $R$ is
computationally intensive. While gradient based optimization methods
seem to be applicable, since they end up evaluating our expensive
function many times more than non-gradient based methods, using them
isn't realistic.

Due to these two constraints, I opted for
#link("https://julianlsolvers.github.io/Optim.jl/stable/algo/samin/")[SAMIN].

= Analytical Fit

The details of finding analytical expressions for numerically obtained
data is out of this report's scope. It suffices to link to the library
I used to perform it:
#link("https://github.com/astroautomata/SymbolicRegression.jl")[SymbolicRegression.jl]

= Results

The most promising analytical fit was:
#image("fig1.png")
$
    text("Eq3"): R = N ^ (-0.6867185171435936) + 1.0038336128656058
$


= Future Plans

- Memoize (cache) the expensive simulation to enable better optimization and data fit.
- Use maximum likelihood estimation (MLE) to find $gamma$ and set $tau$ equal to it. This will simplify the optimization problem as there'll be one less parameter to optimize for.
