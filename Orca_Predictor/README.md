# ORCA_1M Predictor — Technical Notes

This document covers the design decisions specific to the Orca Predictor: how Orca's contact-map output is mapped onto the GAME API, the new `interaction_matrix` readout, the `msgpack-numpy` response path, and the current handling of flanks and prediction ranges. For build/run/usage instructions see the top-level [`README.md`](../README.md).

---

## 1. Orca Readout

The 1 Mb models (`h1esc_1m` for H1-ESC, `hff_1m` for HFF) take a 1 Mb sequence and predict a **2D contact map**: a 250 × 250 matrix where entry `(i, j)` is the predicted interaction frequency between bin `i` and bin `j`. Each value in the matrix represents a 4Kbp by 4Kbp region in log scale (log fold over distance).

The 1 Mb models expect sequences of exactly 1,000,000 bp. The Predictor does not pad or trim to 1 Mb itself, so the Evaluator is responsible for supplying sequences of the expected length (flanks are applied before encoding and count toward that length). Sequences longer than 1,000,000 bp, or whose length is not a multiple of 4,000 bp (one bin), are rejected with `prediction_request_failed`. Shorter sequences are accepted but can produce unreliable results and are not recommended at this stage (see future work below).

## 2. The `msgpack-numpy` response path

To create efficient message passing for large matrices between Evaluators and Predictors, the ORCA Predictor includes functionality for `msgpack-numpy` responses. The predictions are coded as numpy arrays if Evaluators can handle that response format, otherwise the Predictions are converted to lists. 

The following patch in the code allows for this functionality:

```python
import msgpack_numpy as m
m.patch()
```

Format selection using the request headers. 

1. `application/msgpack-numpy` → arrays sent as native NumPy (most efficient).
2. `application/msgpack` → standard MessagePack.
3. `application/json` → default fallback.

Serializing of predictions is done based on the Evaluator accept header. 

```python
# once per request, before the task loop
accept_header = request.headers.get("Accept", "").lower()
send_numpy = "application/msgpack-numpy" in accept_header

# per task
if send_numpy:
    orca_preds_serializable = orca_preds
else:
    orca_preds_serializable = {k: v.tolist() for k, v in orca_preds.items()}
```

## 3. File map

| File | Responsibility |
|---|---|
| `predictor_RestAPI.py` | Flask app; `/formats`, `/help`, `/predict`; orchestrates validate → ORCA readout/type/range checks → preprocess → predict per task (cached per resolved cell type) → encode; assembles the per-task response. |
| `orca_model.py` | Loads the Orca 1 Mb resources and the `h1esc_1m` and `hff_1m` models; picks the model from the task's cell type (HFF, otherwise H1-ESC); encodes sequences and runs the model; returns `({seq_id: 250×250 ndarray}, cell_type_actual)`. |
| `schema_validation.py` | `validate_request_payload` (schema) and `preprocess_data` (flanks, then sequence checks: non-empty, `A/T/C/G/N` only, ≤ 1,000,000 bp, length a multiple of 4,000 bp). |
| `error_checking_functions.py` | `APIError` hierarchy and all individual field checks. |
| `predictor_content_handler.py` | `decode_request` / `encode_response`, including the `msgpack-numpy` path. |
| `config.py` | Predictor name + versioning, supported wire formats, help-file path. |
| `predictor_help_message.json` | Metadata served by `/help` (model, schema version, features, cell types, species, authors, input size, bin size). |
| `orca_predictor.def` | Apptainer recipe: `orca_env`, custom Selene fork, Orca repo + Zenodo weights, run/start scripts. |

---

## 4. Future work

- Implement `prediction_ranges`
- Encapsulate other resolution ORCA models (e.g up to 256Mbp) to allow for flexibility in sequence lengths
- Implement functionality for custom sequence size prediction


