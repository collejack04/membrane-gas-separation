# Membrane Gas Separation — Interactive Demo

Interactive single-stage CO₂/N₂ membrane gas separation model using the Weller–Steiner complete-mixing model.

**Live demo:** https://collejack04.github.io/membrane-gas-separation/
**Repo:** https://github.com/collejack04/membrane-gas-separation

## 1. Project overview

What problem are we solving? Power plants, gas wells and farms all make a gas mix, and a thin plastic film can pull the CO₂ out without boiling a solvent. This project asks how good one membrane stage can be — and shows live why it cannot give high purity *and* high recovery at the same time, for a given feed.

## 2. Engineering objective

Predict, for a binary CO₂/N₂ feed: permeate purity, CO₂ recovery, retentate composition, membrane area, permeance and flux — as the user moves feed composition, selectivity, permeability, thickness, feed and permeate pressure, stage cut and feed flow.

## 3. Model

Single-stage, binary, complete-mixing (Weller–Steiner) model. Fast gas A = CO₂, slow gas B = N₂.

```
J_i = Q_i · (p_feed·x_i − p_perm·y_i)      flux = permeance × driving force
α = Q_A / Q_B                              selectivity
Q [GPU] = P [Barrer] / thickness [µm]
y/(1−y) = α·(x − r·y) / ((1−x) − r·(1−y))  Weller–Steiner, r = pP/pF
Recovery = θ·y / xF,  θ = P/F,  x = (xF − θ·y)/(1 − θ)
Area = permeate flow / total flux
```

Assumptions: binary, isothermal, steady state; both sides well mixed; Q constant (no plasticisation, no concentration polarisation); no pressure drop; ideal gas. Full derivation, worked example and limits in [`docs/theory.md`](docs/theory.md).

Presets are illustrative teaching values within textbook ranges (glassy-polymer CO₂/N₂ selectivity of order 20–50, CO₂/CH₄ of order 15–35 — Baker; Seader et al.), not measurements for a named commercial membrane.

## 4. Interactive demo

Open `index.html` locally — no build step, no server needed — or use the live site above.

Sliders: feed CO₂ fraction (5–50%), selectivity α (5–100), CO₂ permeability (10–1000 Barrer), selective-layer thickness (0.1–2 µm), feed pressure (2–20 bar), permeate pressure (0.2–1 bar — pulling a vacuum lowers r), stage cut θ (5–90%), feed flow (1–20 mol/s). Three preset real feeds (flue gas, natural gas sweetening, biogas upgrading), a live flow diagram, a purity-vs-recovery curve with a 90% recovery marker, and a second chart of purity and recovery vs stage cut.

## 5. Results

Default case: 15% CO₂, α = 30, 100 Barrer / 0.1 µm (= 1000 GPU), 5 bar → 1 bar, θ = 50%, 10 mol/s → **24.3% purity, 81.0% recovery, 857 m²**.

Vacuum (permeate 0.2 bar, otherwise default): **27.7% purity, 92.3% recovery, 683 m²**.
Natural gas preset (8% CO₂, α = 20, 200 Barrer, 15 bar): **14.3% / 89.2% / 92 m²**.
Biogas preset (40% CO₂, α = 35, 100 Barrer, 8 bar): **66.9% / 83.6% / 261 m²**.

To reach 90% recovery at the default case you need θ ≈ 68% — and purity falls to 19.9%.

## 6. Validation

JS vs Python agreeing is a code check, not independent validation. The independent checks are: (a) the hand-worked default case in `docs/theory.md` §7, and (b) limiting cases, all verified with `src/membrane.py`: α → 1 gives y ≈ 15.1% (≈ feed, no separation); r → 1 gives y ≈ 15.1% and area blows up to 38,221 m²; θ = 5% gives 51.6% / 17.2%, θ = 90% gives 16.2% / 97.5%. The Python and JavaScript solvers agree to 4 significant figures.

## 7. Limitations

Model area is a model area, not a plant-design quote. No cross-flow / counter-current pattern, no concentration polarisation, fouling or plasticisation, no multicomponent feed, no water vapour, no non-ideal gas, no cost, compressor work or two-stage/recycle design. For this 15% feed, α = 30, r = 0.20, one stage cannot give both high purity and high recovery — that is the point, and the follow-up is a two-stage design with recycle.

## 8. AI development process

Plan from Model 1 (Muse, 2026-11-19), critique from Model 2 (ChatGPT, 2026-11-30). See [`docs/ai-comparison.md`](docs/ai-comparison.md) for the full prompt, the 10 critique points, and the accept/reject log with reasons. Accepted changes were implemented as v5; v4 is preserved there as the Model 1 baseline.

## 9. How to run

```bash
python3 src/membrane.py
python3 -m http.server 8000   # then open http://localhost:8000
```

Repo layout: `index.html` (static demo), `assets/app.js` (browser solver — same math as Python), `assets/style.css`, `src/membrane.py` (reference Python model), `docs/theory.md`, `docs/ai-comparison.md`.

Publish to GitHub Pages: Settings → Pages → Deploy from branch → `main`, folder `/ (root)`. A standalone WebAssembly build is not required for the assignment's "publicly accessible website demo" requirement.
