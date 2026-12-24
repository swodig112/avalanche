// #import "@preview/elsearticle:3.1.0": *
#import "@preview/physica:0.9.8": *
#import "@preview/cetz:0.5.3"
#import "@preview/beautiframe:0.4.7": *
#let is-preview = "solarized-preview" in sys.inputs

#let bg = if is-preview {
  rgb("#002b36")
} else {
  white
}

#let fg = if is-preview {
  rgb("#839496")
} else {
  black
}

#set page(fill: bg)
#set text(fill: fg)
// Theorem environment configuration
#beautiframe-setup(
    style: "classic",
)

#set page(numbering: "1")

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
    P(Q -> A) dd(t) = w/N A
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
begin by defining $p_i$ as the probability of the next event being a
recovery. Then, $q_i = 1 - p_i$ is the probability of a new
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
        P(X_(t+1) = X_t + 1) &= 1-P(X_(t+1) = X_t - 1)=q_X_t
    $
    Note that for $X_t=0$:
    $
        P(X_(t+1) = X_t | X_t=0) = 1
    $
]<def:markov>

#definition[
    The branching ratio is:
    $
        R = w/α
    $

    This variable controls the criticality regime of the system:
    $
        cases("subcritical"  quad 0<&R<1,"critical" &R=1,"supercritical" &R>1)
    $
]

#definition[
    $
        T_i := t "where" X_t = i "and" X_0,X_1,X_2,...,X_(t-1) != i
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
    Starting from $i$, whether we move up or down, we have progressed one step. This allows us to write the recursion relation:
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
    Assuming $X_0 = i$, the probability that we *hit* $i-1$ after n steps is:
    $
        P_i (T_(i-1)=n)
    $
    and the PGF becomes:
    $
        G_i (z) = sum_(n=1)^oo P_i (T_(i-1)=n) z^n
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

#definition[
    We define the two-variable PGF $F_(i, j) (u,v)$ where coefficients of $u^n$ denote the probability of $T_i = n$ and $v^m$ the probability of $C_j=m$ where $C_j$ is the number of times state $j$ is reached. The initial state is $j$. Additionally, $F_(i j)^(n m)$ denotes the coefficient of $u^n v^m$.
]

#theorem(name: [Step Down], label: <thm:stepdown>)[
    
    $
        P(C_i=m) = sum_n F_(i-1,i)^(n, m) = p_i q_i^(m-1)
    $
]

#proof[
    For notational convenience we define:
    $
        F_i (u,v) = F_(i-1, i) (u, v)
    $

    We split the problem in two cases. In the first case, the process takes one step down and reaches $i-1$:
    $
        u v p_i
    $

    In the second case, it goes up to $i + 1$ and comes back down (as it eventually should due to #env-ref(<thm:absorption>)). In this case, we have arrived at a previous state which allows us to write a relation for $F_i (u,v)$:
    $
        F_i (u,v) &= u v p_i + u v q_i G_(i+1) (u) F_i (u,v)\
        F_i (u,v) &= (u v p_i)/(1-u v q_i G_(i+1) (u))
    $

    By expanding the denominator:
    $
        F_i (u,v)
            &= (u v p_i)/(1-u v q_i G_(i+1) (u))\
            &= u v p_i sum_k u^k v^k q_i^k G_(i+1)^k (u)\
            &= p_i sum_k u^(k+1) v^(k+1) q_i^k G_(i+1)^k (u)
    $

    By a change of variables $m=k+1$:
    $
        F_i (u,v)
            &= p_i sum_(m=1)^oo u^(m) v^(m) q_i^(m-1) G_(i+1)^(m-1) (u)
    $

    We can extract $F_(i-1,i)^(n m)$ from it:
    $
        F_i^(n m) = p_i q_i^(m-1) [u^(n-m)]G_(i+1)^(m-1) (u)
    $

    // Where $(G_(i+1)^(m-1) (u))_(n-m)$ is the coefficient of $u^(n-m)$ in $G_(i+1)^(m-1) (u)$.
    Now we write the LHS of the theorem and insert the expression we've obtained:
    $
        sum_n F_(i-1,i)^(n, m)
            &= sum_n p_i q_i^(m-1) [u^(n-m)]G_(i+1)^(m-1) (u)\
            &= p_i q_i^(m-1) sum_n [u^(n-m)]G_(i+1)^(m-1) (u)\
            &= p_i q_i^(m-1) sum_n [u^(n-m)] (sum_(r=1)^oo g_r u^r)^(m-1)\
            &= p_i q_i^(m-1) sum_n [u^(n-m)] (sum_(k=0)^oo a_k u^k)
    $

    Where:
    $
        a_k = sum_(r_1+r_2+...+r_(m-1)=k) g_r_1 g_r_2 ... g_r_(m-1)
    $

    Therefore:
    $
        sum_k a_k
            &= sum_k sum_(r_1+r_2+...+r_(m-1)=k) g_r_1 g_r_2 ... g_r_(m-1) \
            // &= sum_r g_r \
            &= G_(i+1)^(m-1)(1) \
            &= 1
    $

    Hence:
    $
        sum_n F_(i-1,i)^(n, m)
            &= p_i q_i^(m-1) sum_n [u^(n-m)] (sum_(k=0)^oo a_k u^k) \
            &= p_i q_i^(m-1)
    $
    
]

== Connection to the Avalanche PGF

Since our process starts at $1$ and ends at $0$, letting $S$ denote the avalanche size:
$
    S &= (T_0 + 1)/2,\
    T_0 &= 2S - 1.
$

Using #env-ref(<thm:stepdown>) we trivially obtain:
$
    P(S=s) = p_1 sum_(m=1)^s q_1^(m-1) [u^(2s-m-1)] G_2 (u)^(m-1)
$

== Recursive Sampling of Avalanche Size

We've already established $P(C_j = m) = p_j q_j^(m-1)$. Let's apply this to the first level:
$
    P(C_1=m) = p_1 q_1^(m-1)
$

Once the step down from the first level, the process is dead. Thus, we can claim this is exactly the number of upward transitions from level $1$.

#definition[
    Let $M_i$ denote the total number of upward transitions from level $i$ in the entire process.
]

Trivially $M_0 = 1$ (denoting the forced initial upwards transition to $1$) and $M_1 ~ P(C_1=m) - 1$. Assuming $M_1 = m_1$, $M_2 tilde sum_(j=1)^(m_1) P(C_2 = m)$. This can be generalized:
$
    "if" M_i=m_i "then" M_(i+1) = sum_(j=1)^(m_i) c_(i+1,j),\
    c_(i+1,j) ~ P(C_(i+1)=m).
$

Or equivalently:
$
    M_(i+1) | M_i=m_i = sum_(j=1)^(m_i) c_(i+1,j), \
    c_(i+1,j) ~ P(C_(i+1)=m).
$

Since we know $M_0 = 1$ we can recursively sample the avalanche size distribution.

#theorem(name: [Recursive Sampling])[
    $
        M_(i) | (M_(i-1)=m_(i-1))  ~ "NegBin"(m_(i-1),p_(i)).
    $
    where:
    $
        "NegBin"(m_(i-1),p_i) = binom(m_(i-1)+m_i-1,m_i) p_i^(m_(i-1)) q_i^(m_i).
    $
]

#proof[
    Starting from #env-ref(<thm:stepdown>):
    $
        P(C_i=m) = p_i q_i^(m-1)
    $

    We define:
    $
        K_i = C_i - 1
    $

    Which shows the number of upward transitions before going down to $i-1$. Note that $C_i$ counted the number of times we were in state $i$ before going to $i-1$. Its distribution is:
    $
        P(K_i=k) = p_i q_i^k
    $

    Now suppose $M_(i-1) = m_(i-1)$. For every upward transition to $i$ we need to draw a $K_i$ to find $M_i$:
    $
        M_i &= sum_(j=1)^(m_(i-1))k_(i,j)\
        k_(i,j) & tilde K_i
    $

    Next we write its PGF and use it to find its PMF.

    The PGF of each $K_(i,j)$ is:
    $
        G_K_(i,j) (z) = sum_(k=0)^oo p_i q_i^k z^k = p_i/(1-q_i z)
    $

    Since their sum is independent the total PGF is the product of their PGF:
    $
        G_K_i (z)
            &= G_(K_(i,j))^(m_(i-1)) (z) = (p_i/(1-q_i z))^(m_(i-1)) \
            &= p_i^(m_(i-1)) sum_(m_i=0)^oo binom(m_(i-1)+m_i -1, m_i) q_i^(m_i) z^(m_i)
    $

    Thus:
    $
        P(M_i = m_i | M_(i-1) = m_(i-1)) = binom(m_(i-1)+m_i -1, m_i) p_i^(m_(i-1)) q_i^(m_i)
    $

    This is known as the Negative Binomial Distribution:
    $
        M_i | M_(i-1) = m_(i-1) tilde "NegBin"(m_(i-1),p_i)
    $
    

    
]

By sampling all $M_i$ we can obtain the avalanche size sample:
$
    S = sum_(i=0)^N M_i, quad M_0=1.
$

This sampling method is implemented in Julia as follows:
```julia
using Distributions
function negbin_sample_avalanche(N, R)
    M = 1
    size = 1
    for level=1:N-1
        p = N / (R * (N - level) + N)
        M = rand(NegativeBinomial(M, p))
        if M == 0
            break
        end
        size += M
    end
    return size
end
```

