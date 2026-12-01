# Requirement 5 — Two-model comparison (Model 2 run 2026-11-30, ChatGPT)

Project: Membrane gas separation, single-stage CO2 / N2.
Live site: https://collejack04.github.io/membrane-gas-separation/
Repo: https://github.com/collejack04/membrane-gas-separation
Status 2026-11-19: site is live and verified — default case 24.3% purity,
81.0% recovery, 857 m2. Update 2026-11-24: v3 is live and verified —
8 sliders (permeate-pressure/vacuum slider added), three preset feeds,
a live flow diagram and a second chart. Update 2026-11-30: v4 is live —
colours-only redesign, same numbers. Model 2 ran 2026-11-30: ChatGPT,
critique pasted below in section 3, accept/reject filled in by Jack
with Muse. v4 is preserved here as the Model 1 baseline; accepted
changes are implemented as v5, so the story is initial AI → independent
critique → engineering judgment → revised model. Upload this file
(Add file > Upload files) once section 3 is filled in.

## 1. Model 1 — the plan that was actually built

Model 1: Muse (the assistant in this chat), 2026-11-19.
Topic chosen after McCabe-Thiele was rejected — Jack had already done
it for two videos this semester and wanted something new to learn.

Plan Model 1 gave, and what was built from it:
- Single-stage, binary, complete-mixing (Weller-Steiner) model.
  J_i = Q_i * (pF*x_i - pP*y_i); alpha = Q_A/Q_B;
  Q [GPU] = P [Barrer] / thickness [um];
  y/(1-y) = alpha * (x - r*y) / ((1-x) - r*(1-y)), r = pP/pF.
  Solved by bisection on y.
- Static site (index.html + assets/app.js + assets/style.css), no build
  step, GitHub Pages. Python reference model in src/membrane.py with
  the identical solver, verified to agree.
- Sliders: feed CO2% (15% default), selectivity alpha (30), permeability
  (100 Barrer), thickness (0.1 um = 1000 GPU), feed pressure (5 bar),
  permeate pressure (1 bar default, 0.2–1 bar — pulling a vacuum lowers
  r = pP/pF), stage cut theta (50%), feed flow (10 mol/s).
- Live outputs + purity-vs-recovery curve with the current point marked.
- v3 additions: three preset feeds (flue gas 15% CO2/5 bar, natural gas
  8% CO2/15 bar, biogas 40% CO2/8 bar), a live flow diagram, and a
  second chart of purity and recovery vs stage cut.
- Full derivation, assumptions and limits in docs/theory.md.
- Deliberate scope decisions in the plan: complete-mixing, not
  cross-flow; one stage, not two-stage/recycle; static JS, not a
  WebAssembly build (the brief recommends a standalone WASM build on
  GitHub Pages, it does not require one — the static demo satisfies
  "publicly accessible website demo").

Verified numbers (python3 src/membrane.py, same as the live site):
- Default (theta=0.50): y = 0.243, recovery = 0.810, area = 857 m2,
  retentate x = 0.057.
- Low cut (theta=0.02): y = 0.552, recovery = 0.074.
- High cut (theta=0.83): y = 0.172, recovery = 0.956.
- Vacuum (pP 0.2 bar, everything else at default): y = 0.277,
  recovery = 0.923, area = 683 m2 — verified with the Python solver
  2026-11-24 (r drops 0.20 -> 0.04, so purity and recovery both rise).
- Presets (verified in assets/app.js against the same solver):
  natural gas (8% CO2, alpha=20, 200 Barrer, 15 bar) 14.3% / 89.2% /
  92 m2; biogas (40% CO2, alpha=35, 100 Barrer, 8 bar) 66.9% / 83.6% /
  261 m2.

## 2. Model 2 — paste-ready critique prompt (run this in a DIFFERENT model)

Copy everything below the line into a second model (e.g. ChatGPT,
Claude, or Gemini — pick one Jack has access to, and record its name
in the table in section 3). Attach docs/theory.md and src/membrane.py,
or paste the plan in section 1 above.

---
You are critiquing a plan for an undergraduate Separations and
Processes AI project, not building it from scratch. The plan is in
section 1 above: a single-stage, binary, complete-mixing membrane
gas separation demo (CO2/N2, Weller-Steiner model, bisection solver),
as a static GitHub Pages site with sliders for feed CO2%, selectivity,
permeability, thickness, feed pressure, permeate pressure (0.2–1 bar,
vacuum), stage cut and feed flow, three preset real feeds (flue gas,
natural gas sweetening, biogas upgrading), a live flow diagram, plus
a live purity-vs-recovery curve and a second chart of purity and
recovery vs stage cut.

Critique it in detail, and be specific enough that I can accept or
reject each point:
1. Math: is the Weller-Steiner equation stated and solved correctly?
   Check the driving-force terms, the pressure ratio r, the balance
   x = (xF - theta*y)/(1-theta), recovery = theta*y/xF, and the hard
   limit y <= xF/theta. Flag any sign, unit, or definition error.
2. Units: permeability (Barrer) vs permeance (GPU) — is
   Q [GPU] = P [Barrer] / thickness [um] right, and is the 100 Barrer
   / 0.1 um = 1000 GPU example right? Is the area calculation
   (area = permeate flow / total flux) dimensionally consistent?
3. Model limits: what does complete-mixing miss vs a real cross-flow
   module? Does it over- or under-predict purity, and by roughly how
   much? What assumptions (constant Q, no plasticisation, no pressure
   drop, ideal gas, isothermal) are most likely to break first for
   CO2/N2, and should any be stated more strongly?
4. Demo design: are the slider ranges sensible (alpha 5-100, feed
   2-20 bar, permeate 0.2-1 bar, theta 5-90%)? Is there a range where the solver breaks,
   gives y > 1, or a misleading result? Is the default case
   (15% CO2, alpha=30, 5 bar -> 1 bar, theta=50% -> 24.3% purity,
   81.0% recovery, 857 m2) realistic for a real polymer membrane?
   What about the vacuum case (permeate 0.2 bar -> 27.7% purity,
   92.3% recovery, 683 m2) — is that gain realistic, and should the
   demo say anything about the cost/energy of pulling the vacuum?
   Are the three preset feeds realistic as stated?
5. Presentation story: is "one stage cannot give high purity AND
   high recovery" the right takeaway, and what is the single most
   important number or slider move to show live in class?
6. What is missing for an undergraduate to explain this cold, and
   what would you change, add, or remove — with a reason for each?
   Rank your changes: must-fix, should-fix, nice-to-have.
---

## 3. Accept / reject log — Model 2 is ChatGPT, run 2026-11-30

ChatGPT's overall grade was ~8/10, with praise for the interactive model,
Python reference, theory page and live calculations. Its 10 points, with
Jack's decisions (made with Muse, 2026-11-30):

| # | Model 2 point | Accept / reject | Reason / what changed |
|---|---------------|-----------------|-----------------------|
| 1 | Presets need stronger justification — α=35 for what membrane, at what temperature, from what data? | ACCEPT in part | Fair. Presets are now labelled on the site as illustrative teaching values within textbook ranges (glassy-polymer CO2/N2 α of order 20–50, CO2/CH4 of order 15–35, Baker; Seader et al.), not measurements for a named commercial membrane. No specific dataset was invented — that would be fabrication. |
| 2 | Site makes the model sound more realistic than it is — "real plants use vacuum", "real modules beat complete mixing by 10–20% in purity" too broad | ACCEPT | Fair. Softened on the site and in theory.md: vacuum is "one reason some plants pull a vacuum — you pay for the pump", and cross-flow/counter-current "can predict different performance and are generally more representative", with no 10–20% number claimed. |
| 3 | Area calculation (A = P/(J_A+J_B), 857 m²) needs its assumptions stated more obviously | ACCEPT | Fair. Added an assumptions note next to the area output on the One stage tab and in Theory §6: model area, not a plant-design quote — constant Q, no pressure drop, no support/mass-transfer resistance, no concentration polarisation, no fouling, no temperature effects. |
| 4 | Needs actual validation — JS vs Python agreeing is code check, not independent validation. Suggests hand calc, published example, or limiting cases | ACCEPT (limiting cases + hand calc); REJECT published example for now | Limiting cases added to Theory, all verified with src/membrane.py 2026-11-30: α→1 gives y≈15.1% (≈xF, no separation); r→1 gives y≈15.1% and area blows up to 38,221 m²; θ=5% gives 51.6%/17.2%, θ=90% gives 16.2%/97.5%. The hand-worked default case in Theory §7 (24.3%/81.0%/857 m²) is the independent hand calc. A published-example reproduction is noted as future work, out of scope for this submission. |
| 5 | Graph could communicate more — add 90% recovery / 90% purity markers, or a desired-specification input | ACCEPT in part | Added a 90% recovery marker and a live target readout: at the default case, 90% recovery needs θ≈68% and gives only 19.9% purity. Rejected a 90% purity marker — unreachable at the default case (max ~55% at low θ), so it would be misleading. A full desired-spec input box was rejected for now; the target readout does the design job without a new solver. |
| 6 | Too much "AI project" language — engineering should be the star, AI process a separate section | REJECT major change | The brief requires AI-process documentation, so the AI Project tab has to say so. The One stage tab already leads with the engineering problem, and the AI framing lives in its own tab. No code change. |
| 7 | GitHub repo could look more polished — description, website, topics | ACCEPT | Easy, Jack does it in GitHub Settings (not code): description "Interactive single-stage CO2/N2 membrane gas separation model using the Weller–Steiner complete-mixing model", website https://collejack04.github.io/membrane-gas-separation/, topics chemical-engineering, membrane-separation, gas-separation, co2-capture, process-design. |
| 8 | README should be restructured — Overview, Objective, Model, Demo, Results, Validation, Limitations, AI Process, How to Run | ACCEPT | README rewritten in that structure in v5. |
| 9 | Permeability vs permeance distinction should be visually prominent, not buried in theory | ACCEPT | Added a prominent callout on the One stage tab: "Selectivity → separation, Permeance → area". Theory already explained it well; now it is visible on the demo itself. |
| 10 | "One stage cannot give high purity and high recovery" needs qualification — depends on feed, α, r, θ, definition of "high" | ACCEPT | Fair. Qualified everywhere on the site: "For this 15% feed, α=30, r=0.20, one stage cannot give both high purity and high recovery." |
| — | "Do not change anything yet — preserve v4 as the AI #1 baseline" | ACCEPT in part | v4 is preserved here as the baseline (recorded above). Accepted changes above are implemented as v5, which is exactly the story ChatGPT describes: initial AI → independent critique → engineering judgment → revised model. |

Model 2 name: ChatGPT  Date run: 2026-11-30
Model 1 name: Muse  Date: 2026-11-19

Decisions already made by Jack / Model 1 (record these as the baseline,
so the comparison is honest):
- Complete-mixing over cross-flow: ACCEPTED (for now) — explainable in
  one equation, textbook model (Seader et al., Geankoplis); cross-flow
  is the stated "want to learn next".
- One stage over two-stage/recycle: ACCEPTED — the tradeoff is the
  point; two-stage is the follow-up, not this demo.
- Static JS over WebAssembly: ACCEPTED — brief recommends WASM, does
  not require it; static site deploys as-is and the Python model is
  the auditable reference.
- Bisection over a closed-form solve: ACCEPTED — never diverges at
  extreme theta or r, which matters for live sliders.

Model 2 name: ChatGPT  Date run: 2026-11-30
Model 1 name: Muse  Date: 2026-11-19

## 4. Presentation outline (for the YouTube video, req. 2-3)

Jack's usual pattern: record, verbatim transcript, critique against
the source, re-record if needed. Same shape works here — record a
practice run first, then the final.
Suggested run-through, ~6-8 minutes, demoing the live site:
1. (30s) Why membranes, why CO2/N2 — carbon capture / flue gas, 15% feed.
2. (1 min) The one equation: flux = permeance x driving force; what
   lives inside Q (solution-diffusion, in one sentence).
3. (1 min) Permeability vs permeance — 100 Barrer / 0.1 um = 1000 GPU;
   permeability sets area, selectivity sets separation.
4. (2 min) Live demo: default 24.3% / 81.0% / 857 m2; move theta to
   ~5% (purity up, recovery collapses) and to ~85% (recovery up,
   purity falls to near feed); move alpha and feed pressure and show
   the curve move.
5. (1 min) The limit: one stage cannot do both; what a second stage
   or recycle would do.
6. (1 min) AI process: plan from Model 1, critique from Model 2,
   what was accepted/rejected and why (section 3 above); what I
   learned / want to learn next.

After recording: paste the practice transcript + AI critique in the
YouTube comments (req. 2), and put the verbatim auto-generated
transcript as a viewable section on the site (req. 3) — both are still
placeholders in index.html, "About this AI project".

## 5. Remaining checklist (req. 1-7)

- [x] 1. Website demo — live at collejack04.github.io/membrane-gas-separation,
      v3 verified live 2026-11-24 (8 sliders incl. permeate pressure,
      presets, flow diagram, second chart); all 7 files in the repo (index.html, README.md, assets/app.js,
      assets/style.css, docs/theory.md, src/membrane.py, .gitignore).
      Note: .github/workflows/pages.yml exists locally but was NOT
      uploaded; not needed — Pages was turned on manually in Settings.
      Upload it only if you want auto-deploy on future pushes.
- [x] 2. YouTube presentation video — recorded 2026-11-30, 16:11,
      "Membrane Gas Separation": https://youtu.be/NtyMPwTFh2o
      (second recording; first practice recording 17:47 at
      https://youtu.be/HltPsNBG930). Link + embed added to index.html
      (AI Project tab) as v6.
- [x] 3. Verbatim transcript — full verbatim transcript of the second
      recording (125 lines, [0:00]–[16:04]) added as a viewable
      scrollable section on the site (AI Project tab) as v6.
      Still to do on YouTube: paste the practice transcript + AI
      critique in the video comments (req. 2).
- [ ] 4. Documentation — theory.md is done; fill in the "About this
      AI project" section in index.html with the Model 1 / Model 2
      names, prompts, iteration notes and this file's accept/reject log.
- [x] 5. Two-model comparison — run 2026-11-30 in ChatGPT; section 3
      filled in with 10 points, accept/reject and reasons; accepted
      changes implemented as v5. Upload this file to the repo.
- [ ] 6. Attribution — solo or group? Not yet stated. If solo, record
      "individual submission, max 50 points"; if a group, add each
      member + contribution before submission.
- [ ] 7. In-class presentations — last day of class + final exam
      time/location; dates not yet in the brief Jack pasted.

Post-submission additions (2026-12-01, after watching classmates
present): a Two-stage + recycle tab — the same solver run twice, with
the stage-2 retentate optionally recycled to the feed (fixed-point
iteration; JS and Python agree: two-stage 39.1% / 65.2% / 1,205 m²,
with recycle 34.9% / 77.5% / 1,675 m²) — and a Real world tab with
verified examples (MTR Polaris at Mongstad, UOP Separex, Evonik
Sepuran Green). No version badge is shown on the site any more.

Due: "in a couple of weeks" from 2026-11-19 — no exact date in the
brief Jack pasted. Confirm the exact deadline and the solo/group
question before recording, so the video and attribution match.
