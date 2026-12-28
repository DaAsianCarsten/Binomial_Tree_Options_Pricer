# Binomial Tree Options Pricer

## Overview

A Python implementation of the **Cox-Ross-Rubinstein (CRR) binomial
model** for pricing European and American call and put options. The
pricer uses risk-neutral valuation and supports a continuously
compounded dividend yield. It also calculates Delta, Gamma, Theta, Vega,
and Rho, and stores the underlying-stock and option-value trees for
inspection and visualization.

The accompanying Jupyter notebooks develop the model, visualize
early-exercise decisions, calculate the Greeks, and investigate
convergence toward the Black-Scholes price for European options.

## Features

-   **European and American calls and puts**, with a selectable exercise
    style.
-   **Early-exercise evaluation** for American options by comparing
    continuation value with immediate exercise value at each node.
-   **Continuous dividend yield** in the risk-neutral probability.
-   **Five Greeks:** Delta, Gamma, Theta, Vega, and Rho.
-   **Tree data and visualization:** access to the stock-price tree,
    option-price tree, and a matrix marking nodes where early exercise
    is selected.
-   **Black-Scholes comparison** for European options, including a
    continuous dividend yield.
-   **Randomized property tests** for pricing relationships, bounds, and
    the no-arbitrage condition.

## Repository Structure

``` text
Binomial_Tree_Options_Pricer/
├── notebooks/
│   ├── binomial_pricer_visualization.ipynb
│   ├── greeks.ipynb
│   └── numerical_comparison.ipynb
├── references/
│   ├── BlackScholes.pdf
│   └── Cox-Ross-Rubinstein.pdf
├── src/
│   ├── binomial_option_pricer.py
│   └── black_scholes_pricer.py
├── tests/
│   └── test_binomial.py
├── numerical_comparison_example.png
└── README.md
```

-   `src/binomial_option_pricer.py` implements the CRR tree, American
    early-exercise logic, and Greeks.
-   `src/black_scholes_pricer.py` implements the analytical
    Black-Scholes formula.
-   `notebooks/` contains the model visualization, Greeks, and
    numerical-comparison studies.
-   `tests/test_binomial.py` runs randomized checks of key pricing
    properties.
-   `references/` contains the primary papers used for the binomial and
    Black-Scholes models.

## Installation and Usage

Clone the repository and install the dependencies:

``` bash
git clone https://github.com/DaAsianCarsten/Binomial_Tree_Options_Pricer.git
cd Binomial_Tree_Options_Pricer
pip install numpy scipy matplotlib jupyter
```

The project does not currently include a `requirements.txt` or an
installable package configuration. To use the pricer from a script, add
the `src` directory to the Python import path:

``` python
import sys
sys.path.append("src")

from binomial_option_pricer import binomial_option_pricer

pricer = binomial_option_pricer(
    T=1.0,       # Time to expiration (years)
    N=500,       # Number of time steps
    S=100.0,     # Current underlying price
    sigma=0.20,  # Annualized volatility
    r=0.05,      # Continuously compounded risk-free rate
    K=100.0,     # Strike price
    call=True,   # True: call; False: put
    european=True,  # True: European; False: American
    q_d=0.0      # Continuously compounded dividend yield
)

print(f"Option value: {pricer.V0:.6f}")
input_parameters, calculated_values = pricer.get_parameters()
print(calculated_values)
```

The constructor requires `T`, `N`, `S`, `sigma`, `r`, and `K`. The
optional arguments select call or put (`call`), European or American
exercise (`european`), and dividend yield (`q_d`). The main result is
available as `V0`.

The object also exposes:

-   `option_price_tree`: option values at the nodes of the tree.
-   `stock_price_tree`: underlying prices at the nodes of the tree.
-   `marked_nodes`: entries set to 1 where early exercise is selected
    for an American option.
-   `delta`, `gamma`, `theta`, `vega`, and `rho`: calculated Greeks.
-   `input_parameters` and `calculated_values`: dictionaries of inputs
    and computed quantities.

To run the randomized checks from the repository root:

``` bash
python tests/test_binomial.py
```

The notebooks can be opened with Jupyter:

``` bash
jupyter notebook
```

## Pricing Methodology

For maturity $T$ divided into $N$ equal time steps,

$$\Delta t = \frac{T}{N} $$

The CRR up and down factors are

$$ u=e^{\sigma\sqrt{\Delta t}}, \qquad
d=e^{-\sigma\sqrt{\Delta t}}=\frac{1}{u} $$

With continuously compounded risk-free rate $r$ and dividend yield
$q_d$, the risk-neutral probability of an up move is

$$ q=\frac{e^{(r-q_d)\Delta t}-d}{u-d} $$

The implementation requires $0<q<1$, corresponding to the CRR
no-arbitrage condition. The one-step risk-free growth factor is
$R=e^{r\Delta t}$.

At each node, the continuation value is the discounted risk-neutral
expectation of the two option values in the next time step:

$$ V_{\mathrm{cont}}
=\frac{1}{R}\left(qV_{\mathrm{up}}+(1-q)V_{\mathrm{down}}\right)
$$

For European options, backward induction uses the continuation value at
every pre-expiration node. For American options, the continuation value
is compared with the immediate exercise payoff $g(S)$:

$$
V=\max\left(g(S),V_{\mathrm{cont}}\right)
$$

The nodes where immediate exercise is selected are recorded in
`marked_nodes`. This makes it possible to visualize the early-exercise
region of an American option.

## Validation and Numerical Experiments

The randomized test script runs 1,000 parameter trials and checks
applicable properties, including:

-   **European put-call parity** (for the zero-dividend cases tested).
-   **European multi-period valuation**, comparing backward induction
    with the direct risk-neutral terminal-payoff sum.
-   **American versus European prices:** an American option should not
    be worth less than the corresponding European option with the same
    parameters.
-   **Lower bounds:** intrinsic-value lower bounds for American options
    and discounted-strike lower bounds for European options.
-   **European upper bounds** for calls and puts.
-   **No-arbitrage probability:** parameter sets that produce a
    risk-neutral probability outside $(0,1)$ are rejected.

The numerical-comparison notebook compares European binomial prices with
Black-Scholes prices as the number of time steps increases. It observes
convergence but also shows that the error need not decrease
monotonically. The finite-step error oscillates in a saw-tooth pattern
because the terminal stock-price lattice shifts relative to the strike
price as $N$ changes. When the spot price differs from the strike, the
notebook also observes a beating pattern in the oscillation amplitude.

Black-Scholes is used as a benchmark for European options. The standard
formula does not generally price American options with early-exercise
opportunities; in particular, the implementation rejects American puts
and American options with nonzero dividend yield in the Black-Scholes
function.

![Binomial tree convergence comparison](./numerical_comparison_example.png)

## The Greeks

The pricer calculates five standard sensitivities:

-   **Delta ($\Delta$)**: sensitivity of option value to the
    underlying price.
-   **Gamma ($\Gamma$)**: sensitivity of Delta to the underlying
    price.
-   **Theta ($\Theta$)**: sensitivity of option value to time.
-   **Vega ($\nu$)**: sensitivity of option value to volatility.
-   **Rho ($\rho$)**: sensitivity of option value to the
    risk-free interest rate.

Delta and Gamma are estimated from the first two levels of the binomial
tree. Theta is estimated from the option value at the root and the
middle node two steps ahead. Vega and Rho are estimated using central
finite differences: the tree is repriced after perturbing volatility or
the risk-free rate. The `greeks.ipynb` notebook walks through the
calculations and compares the discrete estimates with Black-Scholes
sensitivities where the continuous model applies.

## Assumptions and Limitations

The CRR implementation uses a recombining tree with equal time steps and
constant volatility, risk-free rate, and dividend yield over the
option's life. It stores the full stock-price and option-price trees, so
the tree construction requires $\mathcal{O}(N^2)$ time and $\mathcal{O}(N^2)$ storage for
$N$ time steps. Vega and Rho require additional tree constructions for
finite-difference estimates.

The Black-Scholes implementation is a separate analytical pricer. It
supports European calls and puts with continuous dividend yield, and the
no-dividend American-call case (where early exercise is not optimal
under the model assumptions). It explicitly rejects American puts and
American options with nonzero dividend yield.

## References

-   Cox, J. C., Ross, S. A., and Rubinstein, M. (1979). "Option Pricing:
    A Simplified Approach." *Journal of Financial Economics*, 7(3),
    229-263.
-   Black, F., and Scholes, M. (1973). "The Pricing of Options and
    Corporate Liabilities." *Journal of Political Economy*, 81(3),
    637-654.

## *Why American-style Calls Never Benefit from Early Exercising (assuming no dividends)

From the tree model, suppose that one node does benefit from early exercising. For American-style call options, the value of the option at this node is given by:

$$
V=\max\left(g(S),\frac{1}{R}\left(q\cdot g(Su)+(1-q)\cdot g(Sd)\right)\right)
$$

where $g(S)=\max(S-K,0)$ is the payoff of the call option at stock price $S$. Recall that $q$ (the risk-neutral probability) in this case is defined by $q:=\frac{R-d}{u-d}$. We have several cases for where the prices are positioned relative to the strike price $K$.

### Case 1: $K\leq Sd< S < Su $

In this case, all the payoff functions are in the money, so


$$
\frac{1}{R}\left(q\cdot g(Su)+(1-q)\cdot g(Sd)\right) = \frac{1}{R}\left(q(Su-K)+(1-q)(Sd-K)\right)=\frac{1}{R}(RS-K)=S-\frac{K}{R} \qquad (1)
$$


and since $R \geq 1$, we have that $S-\frac{K}{R}\geq S-K=g(S)$. So, exercising early isn't optimal in this case.

### Case 2: $Sd< K\leq S < Su$

In this case, we have $g(Sd)=0$, so

$$
\frac{1}{R}\left(q\cdot g(Su)+(1-q)\cdot g(Sd)\right)=\frac{1}{R}\cdot q(Su-K)\qquad (2)
$$

Observe that

$$
\begin{aligned}
&\frac{q}{R} < d\\
\Leftrightarrow &\frac{R-d}{Ru-Rd} < d && (\text{Definition of } q)\\
\Leftrightarrow &R-d < Rud-Rd^2\\
\Leftrightarrow &R-d < R-Rd^2 && (ud=1)\\
\Leftrightarrow &-d < -Rd^2\\
\Leftrightarrow &\frac{1}{d} > R\\
\Leftrightarrow &R < u && (u=1/d)\\
\end{aligned}
$$

which is true because of our no-arbitrage assumption that $d<R<u$. So, plugging in the result that $\frac{q}{R}<d$ into (2), we get that

$$
\frac{1}{R}\cdot q(Su-K) < d(Su-K)=S-Kd \qquad (3)
$$

where that last step uses the fact $ud=1$. Since $d < 1$, we have that $S-Kd>S-K=g(S)$. So, in this case, we have that $\frac{1}{R}\left(q\cdot g(Su)+(1-q)\cdot g(Sd)\right) > g(S)$ meaning that exercising early isn't optimal in this case.

### Case 3: $Sd < S < K\leq Su$

In this case, $g(S)=0$, so the comparison is trivial:

$$
\frac{1}{R}\left(q\cdot g(Su)+(1-q)\cdot g(Sd)\right)=\frac{q}{R}(Su-K)>0=g(S)\qquad (4)
$$

So, in this case, early exercising is not optimal.

### Case 4: $Sd < S < Su < K$

In this case, $g(S)=g(Su)=g(Sd)=0$, making the comparison trivial as exercising early or not will yield zero expected risk-neutral payoff. So exercising early isn't optimal in this case.

In all positions where the strike price is relative to $S,Su$, and $Sd$, we showed that exercising early is not optimal in all cases. Thus, early exercising an American-style call option (with no dividend yields) is never optimal.
