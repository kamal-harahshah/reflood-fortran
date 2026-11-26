# V2 Track 2 Physical Model: Yamanouchi (1968) Quench Front

## 1. Source Verification (Page 1 Bibliographic Check)

- **File:** `papers/yamanouchi_1968.pdf` (`783,743` bytes, `12` pages, PDF 1.4).
- **SHA-256:** `1152e7fba6327dc0cbee415aac518d5b5ea45a4f0fd86290247c5c49d74eb310`.
- **Verified Page 1 Metadata (journal p. 547 / PDF p. 1):**
  - **Author:** **Atsuo YAMANOUCHI** (Hitachi Research Laboratory, Hitachi Ltd., Saiwai-cho, Hitachi-shi). *(Correction to prompt's expected initial: the author is **A. Yamanouchi**, not T. Yamanouchi.)*
  - **Title:** *Effect of Core Spray Cooling in Transient State after Loss of Coolant Accident*.
  - **Journal:** *Journal of Nuclear Science and Technology*, Vol. 5, No. 11, pp. 547--558 (November 1968); Received October 11, 1967; Revised April 26, 1968.

## 2. Geometry and Physical Model (pp. 1--2, 5--8; journal pp. 547--548, 551--554)

- **Experimental setup (p. 2 / p. 548):** 36-rod square lattice ($6 \times 6$, pitch $19.5\text{ mm}$, channel $119 \times 119\text{ mm}^2$), cartridge heater outer diameter $D = 15\text{ mm}$, heated lengths $1,500\text{ mm}$ and $2,500\text{ mm}$, stainless steel (SUS-27) sheath of thickness $\delta = 1\text{ mm}$ ($10^{-3}\text{ m}$) enclosing magnesia (MgO) insulator, atmospheric pressure ($T_{\text{sat}} = 100^\circ\text{C}$).
- **1D thin-wall quench-front model (p. 7 / p. 553):** To isolate axial conduction in the heater sheath without internal heater dynamics, Yamanouchi treats the thin stainless-steel wall ($\delta = 10^{-3}\text{ m}$) as radially lumped at mean axial temperature $T(x, t)$ and sets the water-film temperature to $T_{\text{sat}}$.
- **Wet/dry switching criterion (p. 1, pp. 5--7 / pp. 547, 551--553):** Above a critical wall temperature $T_0$ (observed around $150^\circ\text{C}$ at atmospheric pressure, $T_0 - T_{\text{sat}} \approx 50^\circ\text{C}$), impinging water droplets rebound elastically and the falling film is blown off ("wet front").
  - Wetted region ($z \le 0$, i.e., $T \le T_0$): constant heat-transfer coefficient $h = h_{fb}$.
  - Dry region ($z > 0$, i.e., $T > T_0$): dry heat-transfer coefficient neglected in the front-speed analysis, $h = 0$. *(Note: in Stages II--III cooling-history modeling on pp. 9--11 / pp. 555--557, Eqs. (14)--(23) neglect axial conduction and include fog-flow $h \approx 30\text{ kcal/(m}^2\cdot\text{hr}\cdot{}^\circ\text{C)}$ in the dry region.)*

## 3. Governing Equation, Boundary Conditions, and Closed-Form Velocity (p. 7 / p. 553)

### Moving-frame ODE (p. 7, Eq. (6))
In coordinates $z = x - u t$ moving downward with constant wet-front velocity $u > 0$ (origin $z = 0$ at $T = T_0$, $z \le 0$ wetted, $z > 0$ dry):

$$\lambda_s \delta \frac{d^2 T}{dz^2} + \gamma_s C_s \delta u \frac{dT}{dz} - h(T - T_{\text{sat}}) = 0 \qquad \text{(Eq. 6, p. 7)}$$

Equivalent laboratory-frame PDE (per unit wetted perimeter, matching Track 1 `fin1d` with $q''' = 0$, $T_f = T_{\text{sat}}$):

$$\gamma_s C_s \delta \frac{\partial T}{\partial t} = \lambda_s \delta \frac{\partial^2 T}{\partial x^2} - h(T)\left(T - T_{\text{sat}}\right), \qquad h(T) = \begin{cases} h_{fb}, & T \le T_0 \\ 0, & T > T_0 \end{cases}$$

### Boundary and matching conditions (p. 7 / p. 553)
- $z \to +\infty$ (far dry end): $T \to T_\infty$ (initial dry wall temperature $T_w$).
- $z \to -\infty$ (far wet end): $T \to T_{\text{sat}}$.
- $z = 0$ (wet front): $T(0^-) = T(0^+) = T_0$ and $\left.\frac{dT}{dz}\right|_{0^-} = \left.\frac{dT}{dz}\right|_{0^+}$ (*"$T$: smoothly continuous"*).

### Closed-form relations (p. 7 / p. 553)
Solving Eq. (6) piecewise and matching $T$ and $dT/dz$ at $z = 0$ yields Eq. (7):

$$T_0 - T_{\text{sat}} = \frac{2(T_\infty - T_0)}{\sqrt{1 + \dfrac{4 h_{fb} \lambda_s}{\delta \gamma_s^2 C_s^2 u^2}} - 1} \qquad \text{(Eq. 7, p. 7)}$$

Solving Eq. (7) for $u^{-1}$ gives the exact closed-form quench velocity relation, Eq. (8) and Eq. (8)':

$$u^{-1} = \frac{\gamma_s C_s}{2} \sqrt{\frac{\delta}{h_{fb}\lambda_s}} \sqrt{\left\{\frac{2(T_\infty - T_0)}{T_0 - T_{\text{sat}}} + 1\right\}^2 - 1} = \gamma_s C_s \sqrt{\frac{\delta}{h_{fb}\lambda_s}} \sqrt{\left(\frac{T_\infty - T_0}{T_0 - T_{\text{sat}}}\right)\left(\frac{T_\infty - T_0}{T_0 - T_{\text{sat}}} + 1\right)} \qquad \text{(Eq. 8 / 8', p. 7)}$$

For amply high dry temperature $\frac{T_\infty - T_0}{T_0 - T_{\text{sat}}} \gg 1$, Eq. (8) simplifies to the asymptotic formula (also stated in Conclusions (3), p. 11 / p. 557):

$$u^{-1} \doteq \gamma_s C_s \sqrt{\frac{\delta}{h_{fb}\lambda_s}} \left(\frac{T_\infty - T_0}{T_0 - T_{\text{sat}}}\right) \qquad \text{(Eq. 9, p. 7)}$$

## 4. Dimensionless Groups and Characteristic Length Scales

Yamanouchi (1968) writes the temperature ratio $\frac{T_\infty - T_0}{T_0 - T_{\text{sat}}}$ and the grouping $\frac{4 h_{fb}\lambda_s}{\delta \gamma_s^2 C_s^2 u^2}$ directly without assigning symbol names (p. 7). For verification and grid construction in V2, we introduce explicit symbols for those exact ratios (marked as notation introduced here):

- **Dimensionless wall superheat ratio:** $\Phi = \dfrac{T_\infty - T_0}{T_0 - T_{\text{sat}}} > 0$.
- **Quench Biot number:** $\text{Bi} = \dfrac{h_{fb}\delta}{\lambda_s}$.
- **Quench Peclet number:** $\text{Pe} = \dfrac{\gamma_s C_s u \delta}{\lambda_s}$.
- **Dimensionless quench velocity:** $P = \dfrac{\text{Pe}}{\sqrt{\text{Bi}}} = \gamma_s C_s u \sqrt{\dfrac{\delta}{h_{fb}\lambda_s}} = \dfrac{1}{\sqrt{\Phi(\Phi + 1)}}$ (exact from Eq. 8), with high-$\Phi$ asymptote $P \approx 1/\Phi$ (Eq. 9).
- **Exact 1D axial length scales (from Eq. 6):**
  - Fin conduction-cooling length: $\ell_{\text{fin}} = \sqrt{\dfrac{\lambda_s \delta}{h_{fb}}}$.
  - Wet-region e-folding length ($z < 0$): $\ell_{\text{wet}} = \ell_{\text{fin}} \sqrt{1 + \dfrac{1}{\Phi}}$.
  - Dry-region thermal preheat length ($z > 0$): $\ell_{\text{dry}} = \dfrac{\lambda_s}{\gamma_s C_s u} = \ell_{\text{fin}} \sqrt{\Phi(\Phi + 1)}$.

## 5. Paper Parameters and Empirical Correlations (p. 8 / p. 554)

- **SUS-27 wall properties (p. 8 / p. 554, following Eq. 10):**
  - Density (specific weight $\gamma_s$): $8.1 \times 10^3\text{ kg/m}^3$.
  - Specific heat $C_s$: $0.12\text{ kcal/(kg}\cdot{}^\circ\text{C)}$ ($= 502.416\text{ J/(kg}\cdot\text{K)}$ using $1\text{ kcal}_{\text{IT}} = 4186.8\text{ J}$, `REFERENCE NEEDED`).
  - Wall thickness $\delta$: $10^{-3}\text{ m}$.
  - Thermal conductivity $\lambda_s$: $20\text{ kcal/(m}\cdot\text{hr}\cdot{}^\circ\text{C)}$ ($= 23.26\text{ W/(m}\cdot\text{K)}$).
  - Rewetting temperature $T_0$: $150^\circ\text{C}$ ($T_{\text{sat}} = 100^\circ\text{C}$).
- **Empirical wet heat-transfer correlation (p. 8 / p. 554, Eq. 11):**
  $$h_{fb} = 1.4 \times 10^5 \, G_H^{0.5}\;\text{kcal/(m}^2\cdot\text{hr}\cdot{}^\circ\text{C)} = 1.6282 \times 10^5 \, G_H^{0.5}\;\text{W/(m}^2\cdot\text{K)}$$
  where $G_H \in [1.8, 60]\text{ kg/hr}$ is the water flow rate along one heater rod (Fig. 9--11, p. 8).
- **Assembly-to-rod flow distribution (p. 9 / p. 555, Eq. 13):** $G_H \approx 6 \times 10^{-3} G_c$ for $G_c \in [300, 1500]\text{ kg/hr}$ ($G_H \in [1.8, 9]\text{ kg/hr}$).

## 6. Documented Ambiguities and Print Typos in the Paper

1. **Eq. (8)' print typo (p. 7 / p. 553):** In the scanned PDF (`yam_p7-07.png`), the right-hand radical of Eq. (8)' prints the closing parenthesis before `+ 1` with the overbar stopping before `+ 1`, visually looking like $\sqrt{\left(\frac{T_\infty - T_0}{T_0 - T_{\text{sat}}}\right)\left(\frac{T_\infty - T_0}{T_0 - T_{\text{sat}}}\right)} + 1$. Direct algebraic manipulation of Eq. (8):
   $\left\{\frac{2\Phi + 1}{1}\right\}^2 - 1 = 4\Phi^2 + 4\Phi = 4\Phi(\Phi+1)$ confirms unambiguously that Eq. (8)' equals $\gamma_s C_s \sqrt{\frac{\delta}{h_{fb}\lambda_s}}\sqrt{\Phi(\Phi+1)}$.
2. **Nomenclature typos (pp. 11--12 / pp. 557--558):**
   - Units printed for $A$ (`kcal/m^2·hr·°C`), $u$ (`hr`), and $V$ (`m^3/min`) do not match their definitions in text (`m^2/m`, `m/hr`, `m^3/m`);
   - $G_H$ is printed twice in the Nomenclature table (the first entry `"Total water flow rate through entire assembly"` corresponds to $G_c$ in Eqs. (12)--(13));
   - $l$ is listed as `"Position of wet front (distance from origin) (m)"` in Nomenclature p. 11, whereas Section III(3) p. 9 and Fig. 12 use $x_f$ for the wet front and $l$ for the fog front.
3. **Physical applicability caveat (thin-wall 1D assumption vs fitted $\text{Bi}$):** Eq. (6) assumes uniform temperature across the wall thickness $\delta$ (valid when $\text{Bi} = h_{fb}\delta/\lambda_s \ll 1$), yet fitting Eq. (9) to data in Eqs. (10)--(11) yields effective $h_{fb}$ giving $\text{Bi} \approx 9.4\text{--}54.2$ ($\ell_{\text{fin}} < \delta$). Track 2 verifies numerical solution of the 1D PDE Eq. (6) against Eq. (8) across both $\text{Bi} \ll 1$ and the paper's empirical $\text{Bi} \in [9.4, 54.2]$ range; it does **not** claim 1D thin-wall validity for 2D radial gradients at high Biot number.

## 7. Validity Limits of Eq. (8)

- $T_\infty > T_0 > T_{\text{sat}}$ ($\Phi > 0$), $h_{fb} > 0$, constant wall properties ($\lambda_s, \gamma_s, C_s, \delta > 0$).
- Dry heat-transfer coefficient $h_{\text{dry}} = 0$ and internal heat generation $q''' = 0$ (no decay heat in Eq. 6).
- Infinite axial domain ($L \gg \ell_{\text{wet}}, \ell_{\text{dry}}$) in steady travelling-wave regime (far from initial transient and boundary layers).

## 8. Items Marked REFERENCE NEEDED

1. Exact SI thermochemical vs International Table calorie conversion factor ($1\text{ kcal}_{\text{IT}} = 4186.8\text{ J}$ used here).
2. Dimensionless group labels ($\Phi$, $\text{Bi}$, $\text{Pe}$, $P$) and 1D length-scale formulas ($\ell_{\text{fin}}, \ell_{\text{wet}}, \ell_{\text{dry}}$) derived from Eq. (6) to organize the Track 2 verification grid.
