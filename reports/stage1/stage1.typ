// #import "@preview/elsearticle:3.1.0": *
#import "@preview/physica:0.9.8": *
#import "@preview/cetz:0.5.3"
#import "@preview/beautiframe:0.4.7": *

// Theorem environment configuration
#beautiframe-setup(
    style: "classic",
)
#set document(
    title: "Avalanche Stage 1 Report",
    author: "Soroush Seirani G.",
    date: datetime.today()
)
#set math.equation(numbering: "(1)")
#align(center)[
    #title()
    #context document.author.join("")
    #context document.date.display()
]
#show title: set align(center)

= Network Model

The model examined in this study is a purely excitatory and fully
connected network. Each node is connected to every other node and the
probability of it activating (A) is equal to:
$
    P(Q -> A) dd(t) = A w
$

Where A denotes the number of active neurons. Correspondingly the
probability of a neuron becoming quiescent (Q) is:
$
    P(A -> Q) dd(t) = α
$

The mean field estimation is:
$
    dv(A,t) = (w A)/N Q - α A = (w A)/N (N - A) - α A
$

We can generalize this to arrive at a generation-like description. We'll
begin by defining $q_i$ as the probability of the next event being a
recovery. Then, $p_i = 1 - q_i$ is the probability of a new
excitation:

#align(center)[
#cetz.canvas(
    length: 1cm,
    {
    import cetz.draw: *

    let guide = rgb("#82969A")
    let arrow = rgb("#D0D9DA")

    // Horizontal state levels
    for y in range(4) {
        line(
            (0, y), (8, y),
            stroke: 0.7pt + guide,
        )
    }

    // State labels
    content((-0.15, 0), [$i = 0$], anchor: "east")
    content((-0.15, 1), [$i = 1$], anchor: "east")
    content((-0.15, 2), [$i = 2$], anchor: "east")
    content((-0.15, 3), [$i = 3$], anchor: "east")

    set-style(mark: (end: ">"))
    // First generation
    line((0.8, 1), (1.5, 2),
        stroke: 1pt + arrow, name: "1-1")
    line((0.8, 1), (1.5, 0),
        stroke: 1pt + arrow, name: "1-2")

    // Second generation
    line((1.5, 2), (2.2, 3),
        stroke: 1pt + arrow, name: "2-1")
    line((1.5, 2), (2.2, 1),
        stroke: 1pt + arrow, name: "2-2")

    // Third generation
    line((2.2, 1), (2.9, 2),
        stroke: 1pt + arrow, name: "3-1")
    line((2.2, 1), (2.9, 0),
        stroke: 1pt + arrow, name: "3-2")

    // Label along an arrow
    for y in ("1-1", "2-1", "3-1") {
        content(
            (y + ".start", 50%, y + ".end"),
            padding: 0.12,
            [$script(times) q_#(y.first())$],
    )
    }
    for y in ("1-2", "2-2", "3-2") {
        content(
            (y + ".start", 50%, y + ".end"),
            padding: 0.12,
            [$script(times) p_#(y.first())$],
    )
  }
})
]

In our study, the avalanches begin with one active neuron and every
activation counts towards the avalanche's size.

= Avalanche Probability Mass Function

== Analytic Treatment

To find an analytic expression for the avalanche probability mass
function, we first introduce some definitions and theorems.


#definition[
    Let $X_t$ be our markov chain:
    $
        X := {X_0,X_1, X_2, ...}
    $
    Where $X_t$ is the state the system is in after $t$ steps. It's trivial to show that:
    $
        P(X_(t+1) = X_t - 1) &= N/(R(N-X_t)+N)=p_X_t\
        P(X_(t+1) = X_t + 1) &= 1-P(X_t -> X_t - 1)=q_X_t
    $
]<def:markov>

#definition[
    $
        T_i := t "where" X_t = i "and" X_1,X_2,...,X_(t-1) != i
    $
]<def:hittime>

#definition[
    Assuming $X_0 = i$, the probability that we reach zero after n steps is:
    $
        P_i (T_0=n)
    $
    and the PGF becomes:
    $
        H_i (z) = sum_(n=0)^oo P_i (T_0 = n)z^n
    $
]<def:pgf>

#definition[
    The possibility of arriving at state $j$ after $k$ steps starting from $i$.
]

#theorem(name: [Absorption to Zero], label: <thm:absorption>)[
    // $
    //     forall "initial state" i <= N, sum_(k=0)^oo P_i (k, i-1)=1
    // $
    In infinite time, every avalanche dies. Mathematically:
    $
        forall "initial states" i <=N, H_i (1) = 1 
    $
]
#proof[
    Starting from $i$, whether we move up or down, we have come one step closer to reaching zero. This allows us to write the recursion relation:
    $
        H_i (z) = z(p_i H_(i-1)(z) + q_i H_(i+1) (z))
    $<eq:pgfrec>
    We can impose boundary conditions:
    $
        H_0 (z) &= 1\
        H_N (z) &= z H_(N-1) (z)
    $
    We start from the LHS of #env-ref(<thm:absorption>):
    $
        H_i (1) = h_i = p_i h_(i-1) + q_i h_(i+1)
    $
    And apply the boundary condition at $i=N$:
    $
        h_N = h_(N-1)
    $
    Writing @eq:pgfrec for $N-1$:
    $
        h_(N-1) 
            &= p_(N-1) h_(N-2) + q_(N-1) h_N\
            &= p_(N-1) h_(N-2) + q_(N-1) h_(N-1)
    $
    Since $q_i = 1 - p_i$:
    $
        h_(N-1)
            &= p_(N-1) h_(N-2) + (1-p_(N-1)) h_(N-1)\
            0 &= p_(N-1) h_(N-2) - p_(N-1) h_(N-1)\
            h_(N-1) &= h_(N-2)
    $
    By continuing this until we get to $i=0$:
    $
        h_i = 1
    $
]

#definition[
    The hitting time denotes the first time the process reaches a state.
    For example, if the state equals $i$ at times $t_1,t_2,t_3...$, then $t_1$ is the hitting time.
]

#definition[
    Assuming $X_i = i$, the probability that we *hit* $i-1$ after n steps is:
    $
        Q_i (T_(i-1)=n)
    $
    and the PGF becomes:
    $
        G_i (z) = sum_(n=1)^oo P_i (T_(i-1)=n)
    $
]

// #theorem(name: [Going Down One Step])[
//     $
//         P_i (T_(i-1)=a) = cases(
//         0 &"for even" a
//          ,p_i q_i ^((a-1)\/2) &"for odd" a
//         )
//     $
// ]

To find the recurrence relation, we split the problem in two cases. The first one is when the first move is down; Then, it contributes the following term to the PGF:
$
    z p_i
$

Next, we assume the case it goes up. It contributes the following term:
$
    z q_i G_(i+1)(z) G_i (z)
$

Putting these together:
$
    G_i (z) = z p_i + z q_i G_(i+1)(z) G_i (z)
$

We can obtain a boundary condition and a recurrence relation:
$
    G_N (z) &= z p_N = z "only the first case contributes"\
    G_i (z) &= (z p_i)/(1 - z q_i G_(i+1))
$

We can use these two to construct all the PGFs. For example:
$
    G_(N-1) (z) = (z p_(N-1)) / (1 - z^2  q_(N-1))
$
By expanding the denominator:
$
    G_(N-1) (z)
        &= (z p_(N-1)) (1 + z^2  q_(N-1) + z^4  q_(N-1)^2+...)\
        &= p_(N-1) (z + z^3  q_(N-1) + z^5  q_(N-1)^2+...)
$

Since the coefficients denote the probabilities:
$
    P_(N-1) (T_(N-2) = 1) &= p_(N-1)\
    P_(N-1) (T_(N-2) = 3) &= p_(N-1) q_(N-1)\
    P_(N-1) (T_(N-2) = 5) &= p_(N-1) q_(N-1)^2\
    P_(N-1) (T_(N-2) = 7) &= p_(N-1) q_(N-1)^3\
    dots
$

This can't be generalized to lower states. However, there's a similar PMF which equals $P_i$ at $i=N$ and $i=N-1$.

== Rest
Let $A$ be the number of active neurons which also designates the
current level.

The model could be described as a generation-dependent branching
process. Let $i$ denote the number of active neurons. Every avalanche
starts from _one_ active neuron. The chances of the next event being a
recovery ($A arrow.r Q$) is $q_i$.

// #import "@preview/cetz:0.5.3"

// #cetz.canvas({
//     import cetz.draw: *
//     // circle((0, 0))
//     content((-0.5, 0), "i = 0")
//     content((-0.5, 1), "i = 1")
//     content((-0.5, 2), "i = 2")
//     content((-0.5, 3), "i = 3")
//     line((0, 0), (10, 0))
//     line((0, 1), (10, 1))
//     line((0, 2), (10, 2))
//     line((0, 3), (10, 3))
//     set-style(mark: (end: ">"))
//     line((1, 1), (1.5, 0))
//     line((1, 1), (1.5, 2))
//     line((1.5, 2), (2, 1),)
//     line((), (2.5, 2))
//     line((), (3, 1))
//     line((1.5, 2), (2, 3))
//     content((1.75, 2.5), [$quad q_i$], anchor: "west")
// })

```julia
function negbin_sample_avalanche(N, R, P)
    avch = zeros(P)
    for i=1:P
        D = 1
        size = 1
        for level=1:N-1
            p = N / (R * (N - level) + N)
            D = rand(NegativeBinomial(Int(D), p))
            if D == 0
                break
            end
            size += D
        end
        avch[i] = size
    end
    avch
end
```
