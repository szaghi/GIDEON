# Methodology, Uncertainty & V&V Scope

GIDEON's assessment suite separates four distinct epistemological activities (Roache 1998; ASME V&V 20-2009; Oberkampf &
Roy 2010) and two distinct oracle provenances (**external [AMOS](https://github.com/szaghi/AMOS) truth** versus
**internal standalone tests**). No number in the V&V tables or figures is typed by hand: every entry is computed from
the CSV and log outputs of `scripts/run_report.sh` by `docs/scripts/vv_metrics.py`, `docs/scripts/make_tables.py`, and
`docs/scripts/make_figures.py`.

## Verification vs Validation scope matrix

| Activity | Question answered | Quantitative observable | Owned by GIDEON? |
|---|---|---|---|
| **Code Verification** | Does the compiled discretization approximate the mathematical operator at its formal asymptotic order $p$? | Exact discretization error $E(h) = \|u_h - u_{\mathrm{exact}}\|$, observed order $\hat{p} \pm \sigma_{\hat{p}}$, asymptotic ratio $R_{\mathrm{asymp}} \to 1$, clearance above $U_{\mathrm{ref}} + U_{\mathrm{ro}}(h)$ | **Yes** — [AMOS Oracles](./amos) (`AM1`, `AM2`) and [Internal Suite](./orders) (`A1`–`A5`) |
| **Solution Verification** | On a PDE evolution where $u_{\mathrm{exact}}$ is unknown (or withheld), what is the numerical discretization uncertainty of $u_h$ on the finest grid? | Self-convergence differences $\Delta_{43}, \Delta_{32}, \Delta_{21}$, self-observed order $\hat{p}_{\mathrm{sol}} \pm \sigma_{\hat{p}}$, Roache's Grid Convergence Index $\mathrm{GCI}_{21}$, non-tautological asymptotic ratio $R_{\mathrm{asymp}}$ | **Yes** — Becker MHD shock capture ([AM2](./amos-maxwell)) and wave-packet advection ([A3](./spectral)) |
| **Physical Validation** | Does the continuum mathematical model (governing PDEs, transport closures, boundary conditions) adequately represent physical reality? | Comparison of full-solver predictions + numerical uncertainty $U_{\mathrm{num}}$ against experimental uncertainty $U_{\mathrm{exp}}$ or independent DNS | **No (owned by full PDE solvers such as ADAM)** — GIDEON provides pure differential, interpolation, filter, and line-solver operators, not physical closures or boundary-condition models |
| **Software Contracts & Regression** | Do exact algebraic identities, mirrors, run-time dispatchers, GPU kernels, and pinned baselines hold bit-for-bit or within strict ULP bounds? | Bitwise equality (`0` differing bits), ULP bounds ($\le 64\,\varepsilon$), `IEEE NaN` guards, golden-value diffs, 100 % mutation kill rate | **Yes** — `C1`–`C8` and [Regression](/regression/) (`R1`–`R3`) |

> [!IMPORTANT]
> Comparing a stencil or PDE evolution against an analytical Riemann wave, a visco-resistive Becker MHD shock ODE, or a
> compressible similarity boundary layer is **Code / Solution Verification**, not **Validation**: both sides solve a
> mathematical model with zero experimental error $U_{\mathrm{exp}}$. Physical validation against wind-tunnel,
> shock-tunnel, or DNS datasets (`AMOS` Vault Packs) belongs at the application solver layer.

## Dual-regime quantitative formulas (`vv_metrics.py`)

### 1. Code Verification (known reference truth $u_{\mathrm{exact}}$)

Given resolved grid spacings $h_1 > h_2 > \dots > h_m$ ($m \ge 3$) where the exact error $E_k = \|u_{h_k} - u_{\mathrm{exact}}\|$
exceeds the total measurement floor $U_{\mathrm{floor}}(h_k) = U_{\mathrm{ref}} + U_{\mathrm{ro}}(h_k)$:

1. **Observed order ($\hat{p}$) and order uncertainty ($\sigma_{\hat{p}}$):**
   Log-log ordinary least-squares slope across the finest resolved plateau $(\ln h_k, \ln E_k)_{k=1}^m$:
   $$\hat{p} = \frac{\sum_{k=1}^m (\ln h_k - \overline{\ln h})(\ln E_k - \overline{\ln E})}{\sum_{k=1}^m (\ln h_k - \overline{\ln h})^2}, \qquad \sigma_{\hat{p}} = \max\!\left(\mathrm{SE}_{\mathrm{OLS}},\, \tfrac{1}{2}\lvert \hat{p}_{m-1} - \hat{p}_{m-2}\rvert\right)$$
   where $\hat{p}_i = \ln(E_i / E_{i+1}) / \ln(h_i / h_{i+1})$ are the pairwise slopes and $\mathrm{SE}_{\mathrm{OLS}}$ is
   the standard error of the regression slope. On a uniform 3-grid triplet ($m = 3$, $h_1/h_2 = h_2/h_3 = r$),
   $\hat{p} = \tfrac{1}{2}(\hat{p}_1 + \hat{p}_2)$ and $\sigma_{\hat{p}} = \lvert\hat{p}_2 - \hat{p}_1\rvert / \sqrt{2}$.
2. **Asymptotic-range consistency ratio ($R_{\mathrm{asymp}}$):**
   With finest refinement ratio $r_{21} = h_{m-1}/h_m$:
   $$R_{\mathrm{asymp}} = r_{21}^{\hat{p}_{m-2} - \hat{p}_{m-1}}$$
   In the asymptotic power-law regime $E(h) = C h^p$, $\hat{p}_{m-1} = \hat{p}_{m-2} = p$ and $R_{\mathrm{asymp}} = 1.000$.
3. **Measurement floor budget ($U_{\mathrm{floor}} = U_{\mathrm{ref}} + U_{\mathrm{ro}}$):**
   - **Oracle uncertainty $U_{\mathrm{ref}}$:** $0$ for exact rational rows (`C1`) and 38-digit SymPy-generated `AMOS`
     closed-form fields evaluated in `R16P`; $2.2\cdot 10^{-16}$ for `R8P` transcendental evaluation;
     $2.0\cdot 10^{-14}$ for piecewise Chebyshev Clenshaw ODE tables (`amos_ode_bl`, `amos_ode_mhd`).
   - **Arithmetic round-off floor $U_{\mathrm{ro}}(h)$:** for an $n$-th derivative row $w$ (amplified by inverse-band
     factor $F$ for compact line solves),
     $$U_{\mathrm{ro}}(h) = F\,\varepsilon_{\mathrm{mach}}\!\left(\frac{\sum_o \lvert w_o\rvert\,(\max\lvert q\rvert + \delta_{\mathrm{avg}}\,2/h)}{h^n} + \max\lvert T\rvert\right)$$
     Explainable order degradation occurs whenever $E(h)$ approaches $U_{\mathrm{floor}}(h)$; `R16P` ($\varepsilon \approx 1.93\cdot 10^{-34}$)
     lowers $U_{\mathrm{ro}}(h)$ by 18 orders of magnitude so stencils of order $8$–$12$ reach clean asymptotic plateaus.

### 2. Solution Verification (Roache 1998 Grid Convergence Index, truth withheld)

On a 3-grid triplet $(h_3, h_2, h_1)$ with uniform ratio $r$, $\hat{p}_{\mathrm{sol}} = \ln(\Delta_{32}/\Delta_{21})/\ln r$
implies $r^{\hat{p}_{\mathrm{sol}}} \equiv \Delta_{32}/\Delta_{21}$, so $\mathrm{GCI}_{32}/(r^{\hat{p}_{\mathrm{sol}}}\mathrm{GCI}_{21}) \equiv 1$
would be an algebraic tautology. GIDEON therefore uses a **4-grid refinement sequence** $h_4 > h_3 > h_2 > h_1$ with
uniform ratio $r = h_4/h_3 = h_3/h_2 = h_2/h_1$. Let $R_{h\to 2h}$ denote exact conservative 2-to-1 cell-average
coarsening and define the three reference-free $L_1$ solution differences
$$\Delta_{43} = \|R_{h_3\to h_4} u_{h_3} - u_{h_4}\|_1, \qquad \Delta_{32} = \|R_{h_2\to h_3} u_{h_2} - u_{h_3}\|_1, \qquad \Delta_{21} = \|R_{h_1\to h_2} u_{h_1} - u_{h_2}\|_1$$
without consulting $u_{\mathrm{exact}}$. This yields two independent self-convergence orders $\hat{p}_{32} = \ln(\Delta_{43}/\Delta_{32})/\ln r$
and $\hat{p}_{21} = \ln(\Delta_{32}/\Delta_{21})/\ln r$, an OLS self-observed order $\hat{p}_{\mathrm{sol}} \pm \sigma_{\hat{p}}$
($\sigma_{\hat{p}} = \lvert\hat{p}_{21} - \hat{p}_{32}\rvert/\sqrt{2}$), the fine-grid Roache uncertainty, and a
non-tautological asymptotic ratio:
$$\mathrm{GCI}_{21} = \frac{F_s\,\lvert\Delta_{21}\rvert}{r^{\hat{p}_{\mathrm{sol}}} - 1}, \qquad R_{\mathrm{asymp}} = \frac{\mathrm{GCI}_{32}}{r^{\hat{p}_{21}}\,\mathrm{GCI}_{21}} = r^{\hat{p}_{32} - \hat{p}_{21}}$$
with Roache's multi-grid safety factor $F_s = 1.25$. Where `AMOS` or analytical quadrature also provides the exact benchmark
state $u_{\mathrm{exact}}$ *a posteriori*, the tables report the **coverage ratio** $\mathrm{GCI}_{21} / E_{\mathrm{true}}(h_1)$
to verify directly that the reference-free uncertainty band brackets the true error ($\mathrm{GCI}_{21} / E_{\mathrm{true}} \ge 1$).
