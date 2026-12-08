# No νs is Good News

[2405.00836v2](https://arxiv.org/abs/2405.00836v2) · Review 0.1.0-rc2

**Reproduced in scope.** The printed formula gives 2.68–2.96% matter-power suppression at redshift one. The paper quotes 2%. Selected table values and optical-depth shifts reproduce.

**Limit:** The rounded interval supports the reported one-sided 99% at whole-percent precision. The actual posterior tail above 58 meV remains unknown.

## Checked scope

- The selected printed arithmetic reproduces in two independent codes: the neutrino background numbers, the Table 1 S8 and shift arithmetic, and the optical-depth shifts under the specified fixed-amplitude prescription. The "99% one-sided" exclusion of 58 meV is compatible with the printed interval at whole-percent precision; "3σ" is not recovered from that interval by any Gaussian reading (z = 2.30–2.42), recorded as a reporting difference only; the actual signed-mass posterior tail above 58 meV is unknown. The matter-power suppression printed as 2% is 2.68–2.96% from the paper's own formula, and the lensing prose carries a separate local discrepancy.

Not checked: The rounded interval supports the reported one-sided 99% at whole-percent precision. The actual posterior tail above 58 meV remains unknown.

## Review record

| Claim | Method | Outcome / adequacy | Evidence |
|---|---|---|---|
| C1: Neutrino density conversion — Minimal hierarchy coefficient compatible, generalisation requires a mass convention. | independent\_derivation | held:updated / pass | [EVIDENCE.md](EVIDENCE.md), [reference/c1_c5_numbers.json](reference/c1_c5_numbers.json) |
| C2: Section 2.1, suppression — Matter-power estimate 2.68–2.96% vs 2%; the lensing prose has a separate local discrepancy. | independent\_derivation | held:discrepancy / pass | [EVIDENCE.md](EVIDENCE.md), [reference/c1_c5_numbers.json](reference/c1_c5_numbers.json) |
| C3: Table 1 — Selected printed table arithmetic. | independent\_implementation | held:reproduced / pass | [EVIDENCE.md](EVIDENCE.md), [reference/c1_c5_numbers.json](reference/c1_c5_numbers.json) |
| C4: 58 meV tail and significance — Rounded 99% compatible; 3 sigma not recovered from interval, a reporting qualification only. Actual signed-mass tail unresolved. | independent\_implementation | held:updated / pass | [EVIDENCE.md](EVIDENCE.md), [reference/c1_c5_numbers.json](reference/c1_c5_numbers.json) |
| C5: Optical-depth response — Optical-depth shifts under the specified fixed-amplitude prescription. | independent\_implementation | held:reproduced / pass | [EVIDENCE.md](EVIDENCE.md), [reference/c1_c5_numbers.json](reference/c1_c5_numbers.json) |

[Protocol and provenance](PROTOCOL.md). This review record is retrospective.

## Review provenance

Claude performed the initial check. Codex carried out a separate review with the first-pass results withheld. Recorded model, token and time coverage is supplied in PROVENANCE.json.

Tools: Anthropic Claude (first pass; exact model and reasoning unrecorded); OpenAI Codex (independent calculation: gpt-6.2-astra, high reasoning); Python. Human involvement: The project owner selected the scientific scope and route.

## Replay

~~~sh
python3 reproduce.py
~~~

Python 3.14. Install the pinned dependencies with python3 -m pip install -r requirements.txt in a virtual environment. Replays c1 c5 numbers. Other saved results and documentary checks are supplied as supporting evidence.
