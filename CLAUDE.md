# DualScaleSimulator — Claude Code & Antigravity Advisor Guide (`JEPA-LeanLM` Option B)

## 1. Local Neuro-Symbolic Prover Setup (`Option B`)

This repository is indexed in the local **`JEPA-LeanLM` (`HiveLean-2026` Stage-14 `J_pairs` + `J_stp`)** corpus under domain `user_string_vacua_dualscale` (`143` verified zero-`sorry` theorems across `lean_foundation/DualScaleFoundation/` and `vacua_filter/lean/VacuaFilter/`).

- **Local Ollama Prover (`http://127.0.0.1:11434`)**: `jepa-leanlm:latest` (`DeepSeek-Prover-V2-7B-GGUF:Q8_0`, configured with `num_gpu=26` and `num_ctx=2048` to preserve `>= 5,500 MiB` free VRAM on the local Tesla T4 GPU).
- **Local Premise & Audit Server (`http://127.0.0.1:8094`)**: Provides `POST /v1/jepa/retrieve` (`~31 ms`) and `POST /v1/jepa/prove` (`"use_ollama": true`).
- **Skill**: Activate `.agents/skills/jepa-leanlm-prover/SKILL.md` in Claude Code or Google Antigravity sessions.

## 2. Quick-Start Commands for Sessions in This Repo

```bash
# 1. Retrieve top-5 structurally isomorphic theorems in DualScaleFoundation / VacuaFilter (~31 ms)
curl -s -X POST http://127.0.0.1:8094/v1/jepa/retrieve \
  -H "Content-Type: application/json" \
  -d '{"query": "theorem tadpole_conservation (flux n : ℕ) (h : flux + n = 24)", "domain_filter": "user_string_vacua_dualscale", "top_k": 5}'

# 2. Synthesize & audit a new zero-sorry proof with Option B (jepa-leanlm:latest on Ollama)
curl -s -X POST http://127.0.0.1:8094/v1/jepa/prove \
  -H "Content-Type: application/json" \
  -d '{"target_signature": "theorem tadpole_flux_bound_24 (flux n : ℕ) (h : flux + n = 24) : flux ≤ 24 ∧ (n = 0 → flux = 24)", "domain_filter": "user_string_vacua_dualscale", "use_ollama": true}'
```

## 3. Non-Negotiable Verification Rules
- Never emit `sorry`, `admit`, `sorryAx`, `native_decide`, `unsafe`, `implemented_by`, or `partial def`.
- Every `VacuaFilter` finite check must use `decide +kernel` and every algebraic identity in `DualScaleFoundation` must compile cleanly under `lake build` with `#print axioms` restricted to `{propext, Classical.choice, Quot.sound}`.
- See [`docs/JEPA_LEANLM_ADVISOR_ROADMAP.md`](docs/JEPA_LEANLM_ADVISOR_ROADMAP.md) for the strategic roadmap and newly closed corollaries.
