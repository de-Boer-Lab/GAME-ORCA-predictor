# ORCA_1M Predictor

A [GAME](https://genomic-api-for-model-evaluation-documentation.readthedocs.io/) **Predictor** that wraps the 1 Mb [Orca](https://github.com/jzhoulab/orca) model. Given one or more DNA sequences, the Predictor returns Orca's predicted **3D genome contact map** for each sequence as a 250 × 250 matrix.

Unlike sequence-scoring Predictors that return a scalar (`point`) or a per-base array (`track`), Orca's native output is a 2D contact matrix. This Predictor therefore serves a dedicated **`interaction_matrix`** readout and can return the matrices as raw NumPy arrays over the API using `application/msgpack-numpy`.

**Underlying model:** Zhou, J. (2022). *Sequence-based modeling of three-dimensional genome architecture from kilobase to chromosome scale.* Nature Genetics 54, 725–734. [10.1038/s41588-022-01065-4](https://doi.org/10.1038/s41588-022-01065-4) · [jzhoulab/orca](https://github.com/jzhoulab/orca)

**Container:** Rui (Grey) Guo, with edits from Ishika Luthra and Satyam Priyadarshi.

## Important Links

- To learn more about the GAME Framework ([Main GAME Repository](https://github.com/de-Boer-Lab/Genomic-API-for-Model-Evaluation), [preprint](https://www.biorxiv.org/content/10.1101/2025.07.04.663250v1.full))
- GAME Documentation: [ReadTheDocs](https://genomic-api-for-model-evaluation-documentation.readthedocs.io)
- Pre-built ORCA container image: [Hugging Face](https://huggingface.co/datasets/deBoerLab/Orca_Predictor_GAME/)
- To learn more about Orca: [Orca GitHub Repository](https://github.com/jzhoulab/orca)
- List of all [GAME Modules](https://github.com/de-Boer-Lab/GAME_modules)

---

## What it predicts

- **Model variants:** Orca **1 Mb** models `h1esc_1m` (H1-ESC) and `hff_1m` (HFF).
- **Input:** a 1,000,000 bp (1 Mb) DNA sequence per `seq_id` (after any flanks are added), one-hot encoded with `selene_sdk`. Sequences longer than 1,000,000 bp, or whose length is not a multiple of 4,000 bp (one bin), are rejected. Shorter sequences are accepted but are outside the length the model was trained on, so results may be unreliable.
- **Output:** a **250 × 250** contact matrix per sequence. The 1 Mb window is binned into 250 bins, giving **4 kb resolution** (1,000,000 bp ÷ 250). Values are predicted **log** fold-over-background contact scores.
- **Cell types:** H1-ESC and HFF. A task requesting `HFF` uses the HFF model; any other cell type uses the H1-ESC model and is reported as `cell_type_actual: "H1-ESC"`. · **Species:** *Homo sapiens* (hg38).

> The model always returns log-scale values, so `scale_prediction_actual` is reported as `"log"` regardless of the `scale` requested in the task.

---

## Supported request space

| Field | Supported value(s) | Notes |
|---|---|---|
| `readout` | `interaction_matrix` | `point` / `track` are rejected at `/predict`. |
| `type` (per task) | `conformation_chromatin` | Reported back as `type_actual: ["hi-c"]`. |
| `cell_type` (per task) | `H1-ESC`, `HFF` | `HFF` (case-insensitive) uses the HFF model; any other value uses the H1-ESC model and is reported as `cell_type_actual: "H1-ESC"`. |
| `species` (per task) | `homo_sapiens` | Not checked; predictions are always human and reported as `species_actual: "homo_sapiens"`. |
| `scale` (per task, optional) | `log` / `linear` | Echoed in the response; actual output is always `log`. |
| `prediction_ranges` | **Not supported** | Non-empty ranges are rejected (see [Limitations](#limitations)). |
| `upstream_seq` / `downstream_seq` | optional strings | Appended to each sequence before encoding; they count toward the length checks. |


---

## Run the predictor

```bash
apptainer run --nv orca_predictor.sif <HOST> <PORT>
# e.g.
apptainer run --nv orca_predictor.sif 172.16.47.244 5000
```

`--nv` exposes the GPU to the container. Without it the Predictor still runs, but on CPU (it uses CUDA only if `torch.cuda.is_available()`).

In dev mode the Predictor names itself `ORCA_1M_dev`; inside the container it auto-versions from the Apptainer build date (e.g. `ORCA_1M_20251128-180629_PST`).

---

## Build the container

The Apptainer definition (`orca_predictor.def`) builds everything: Miniconda + `mamba`, the `orca_env` environment, PyTorch (CUDA 11.8), a custom Selene fork, the Orca repo, and the Orca model weights + hg38 reference downloaded from Zenodo.

Expected host layout (the `%files` section copies each Predictor file from the current directory, so build from inside `Orca_Predictor/`):

```
Orca_Predictor/
├── orca_predictor.def
├── README.md                      # technical notes (not copied into the image)
├── predictor_RestAPI.py
├── orca_model.py
├── config.py
├── schema_validation.py
├── error_checking_functions.py
├── predictor_content_handler.py
└── predictor_help_message.json
```

Build:

```bash
cd Orca_Predictor
apptainer build orca_predictor.sif orca_predictor.def
```

---


## API

| Method | Endpoint | Purpose |
|---|---|---|
| `GET` | `/formats` | Lists supported request/response wire formats. |
| `GET` | `/help` | Returns model metadata from `predictor_help_message.json`. |
| `POST` | `/predict` | Runs Orca on the Evaluator sequences. |

**Wire formats** are negotiated through the `Content-Type` (request) and `Accept` (response) headers:

- **Request:** `application/json`, `application/msgpack`
- **Response:** `application/json`, `application/msgpack`, `application/msgpack-numpy`

If the Evaluator's `Accept` header includes `application/msgpack-numpy`, the 250 × 250 matrices are sent as native NumPy arrays. Otherwise they are converted to nested Python lists before JSON/MsgPack encoding.

### Example request

```json
{
  "readout": "interaction_matrix",
  "prediction_tasks": [
    {
      "name": "chr8_region",
      "type": "conformation_chromatin",
      "cell_type": "H1-ESC",
      "species": "homo_sapiens",
      "scale": "log"
    }
  ],
  "sequences": {
    "seq1": "ACGT...<1,000,000 bp>...TGCA"
  }
}
```

### Example response

```json
{
  "predictor_name": "ORCA_1M_20251128-180629_PST",
  "bin_size": 4000,
  "prediction_tasks": [
    {
      "name": "chr8_region",
      "type_requested": "conformation_chromatin",
      "type_actual": ["hi-c"],
      "cell_type_requested": "H1-ESC",
      "cell_type_actual": "H1-ESC",
      "species_requested": "homo_sapiens",
      "species_actual": "homo_sapiens",
      "scale_prediction_requested": "log",
      "scale_prediction_actual": "log",
      "predictions": {
        "seq1": [[0.12, -0.03, ...], ...]
      }
    }
  ]
}
```

`predictions[seq_id]` is a 250 × 250 matrix (list-of-lists in JSON/MsgPack, or a NumPy array under `application/msgpack-numpy`).

---

## Errors

Errors are always returned as JSON, regardless of the `Accept` header, in the form:

```json
{ "predictor_name": "ORCA_1M_20251128-180629_PST", "error": [ { "<error_key>": "<message>" } ] }
```

| HTTP | `error_key` | When |
|---|---|---|
| 400 | `bad_prediction_request` | Malformed payload — missing mandatory keys, unrecognized `readout`/`type`, bad `prediction_ranges` format. |
| 422 | `prediction_request_failed` | Request is well-formed but Orca can't fulfill it — unsupported readout/type at runtime, non-empty `prediction_ranges`, empty sequences, invalid bases (anything outside `A/T/C/G/N`), sequences longer than 1,000,000 bp, or sequence lengths that are not a multiple of 4,000 bp. Length checks apply after flanks are added. |
| 500 | `server_error` | Unexpected backend failure. |

---

## Limitations and future work

- **1 Mb scale, two cell types.** This container serves only the 1 Mb models for H1-ESC and HFF. Other Orca scales (up to whole-chromosome) are not exposed, and any cell type other than HFF falls back to the H1-ESC model.
- **`prediction_ranges` not yet supported.** Requests with non-empty ranges are rejected. 
- **No `linear` conversion.** Even when `scale: "linear"` is requested, the returned values remain log-scale.

---

## Citation

If you use this Predictor, please cite both the GAME framework and the underlying Orca model:

> Zhou, J. (2022). Sequence-based modeling of three-dimensional genome architecture from kilobase to chromosome scale. *Nature Genetics* 54, 725–734.

See [`Orca_Predictor/README.md`](Orca_Predictor/README.md) for the design rationale behind the `interaction_matrix` readout and the `msgpack-numpy` response path.
