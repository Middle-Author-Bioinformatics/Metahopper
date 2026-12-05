# Optional AI run summary

`metahopper_ai_summary.py` creates a brass-tacks report from a saved MetaHopper
run. It first calculates a deterministic evidence summary, then optionally asks
a configured model to interpret it. It never runs assembly, classification,
CheckM, Bakta or HMM searches. The main pipeline can invoke it as an **opt-in**
step after quality/function analysis. It remains off unless `--ai-summary` is set.

## What the report says

- Run/QC: selected bin set and rank, read-record counts and Q30 rates when saved.
- Bins: sequence size, contig count, N50, saved CheckM estimates, annotation
  availability and reassembly outcome. The default near-complete marker category
  requires completeness **at least 90%** and contamination **at most 5%**.
  Missing either score means unassessed. These thresholds do not certify a complete
  genome, a pure bin or formal high-quality MAG status. They need particular care
  for reduced symbionts.
- Pathways per bin: scored-panel percentage, saved panel/selected-route status,
  missing scored components, candidate evidence and unmeasured route steps.
- Component evidence across bins: an explicit component-to-bin table. A
  `candidate_partitioned_panel` means no eligible bin individually covers the
  scored panel but the union across at least two current, successful bins does.
  Separate selected-route union fields retain missing and unmeasured route
  components. Other panel union states distinguish within-bin support, partial combined coverage
  and no accepted evidence.

Only **one rank and bin set** contributes to a report. Nested genus/family/phylum
partitions are never pooled. Failed or stale pathway bins cannot complete a
union, and unassayed components cannot count as detections. A complete target
panel still may leave route steps unresolved. A union across bins is a hypothesis
for follow-up, not proof of transport, expression, metabolism or cross-feeding.
Broad bins may contain several genomes or strains.

The AI adds observations, interpretations, cautions and next checks with evidence
IDs. The script validates those IDs and the response structure. It cannot
mechanically verify every claim in natural-language prose. The measured tables
stay separate and authoritative, and the interpretation is labeled for review.

## Prepare evidence without contacting a provider

```bash
python metahopper_ai_summary.py \
  -i /data/project/Sample01 --rank genus --bin-set final --prepare-only
```

This uses the Python standard library and existing MetaHopper modules. It writes
under `RUN/ai_summary/final/genus/`:

| File | Contents |
| --- | --- |
| `summary.html` | Standalone, offline summary with measured tables and any model interpretation |
| `summary.md` | Same report as editable Markdown |
| `evidence.json` | Exact structured model input and evidence IDs |
| `sources.json` | Local source-relative paths and SHA-256 provenance, not sent to the model |
| `result.json` | Status, request fingerprint, model/usage metadata, validated claims and output hashes |

Inspect the prepared evidence before configuring a hosted model for a client
project. Sequences, raw reads, raw logs, absolute server paths and the pipeline's
full configuration are excluded from the request. Taxonomic bin labels, metrics
and pathway/component calls are included. The sample folder name is replaced
with `sample` unless `send_sample_name` is true. The configured provider receives
that summary and applies its own data-handling terms.

## Configure a model

Copy `ai_summary.example.json` outside the checkout and replace `YOUR_MODEL_ID`
with a model accessible to your account. API keys belong in environment variables,
not this JSON, the pipeline config or command-line arguments.

```bash
cp ai_summary.example.json /data/config/metahopper-ai.json
read -rsp 'Model API key: ' OPENAI_API_KEY
export OPENAI_API_KEY
python metahopper_ai_summary.py \
  -i /data/project/Sample01 -c /data/config/metahopper-ai.json --rank genus
```

The example uses OpenAI's Responses HTTP API. Other protocol choices are:

| `provider` | `base_url` example | Authentication and options |
| --- | --- | --- |
| `openai_responses` | `https://api.openai.com/v1` | Bearer key from `api_key_env`. Uses `max_output_tokens` and `store: false`. |
| `openai_chat` | Your OpenAI-compatible server's API root ending in `/v1` | Bearer key when configured. Uses `max_completion_tokens` by default. Set `token_parameter` to `max_tokens` for compatible servers that require it. |
| `anthropic` | `https://api.anthropic.com/v1` | Key from `api_key_env` via `x-api-key`. Set `anthropic_version` and optional `workspace_id` for your account/API version. |

`base_url` is the API root, not the final `/responses`, `/chat/completions` or
`/messages` endpoint. Models are configurable; the script does not pick a
provider's latest model or silently switch providers. There is no SDK dependency.
OpenAI-compatible servers must support the selected chat protocol and follow the
requested JSON response structure. This includes compatible local servers, for
example an Ollama OpenAI-compatible endpoint, without requiring an Ollama-specific
client.

For an unauthenticated loopback server, set `api_key_env` to `null`, use a URL such
as `http://127.0.0.1:11434/v1`, select `openai_chat`, and explicitly set
`allow_http_localhost: true`. Remote endpoints require HTTPS. Redirects are rejected.
There are no tools, model-driven file/network operations or automatic retries.
One invocation makes at most one model request, with explicit input-character,
output-token and timeout limits. The output allowance can include reasoning
budget depending on the provider/model. An incomplete or invalid response fails
rather than silently omitting findings. `store: false` is an API request option,
not a guarantee about the provider's retention policies.

## Integrate with a new analysis or resume

```bash
python MetaHopper.py --resume /data/project/Sample01 \
  --ai-summary --ai-summary-config /data/config/metahopper-ai.json \
  --ai-summary-rank genus
```

Alternatively place the settings under `ai_summary` in your normal pipeline JSON,
then pass `--ai-summary` without a separate settings file. A separate settings path
is resolved from the calling working directory. The enabled summary rank must be
one of `--ranks`. Configure/run CheckM, annotation and pathways first if you want
those results discussed. An AI configuration by itself does not enable the step.

The main pipeline records summary failures as optional-step warnings and preserves
scientific outputs. Standalone inference returns nonzero on failure, while
retaining a deterministic report when evidence collection succeeded. A failed
call does not present an old successful interpretation as current.

Matching evidence, source hashes, settings and prompt reuse a completed summary
without a new request. Changing them, or damaging an output, invalidates reuse.
Standalone `--force` explicitly makes a new request. Main `--force-overwrite`
does not independently force another identical AI request. Repeating
`--prepare-only` replaces the current report with deterministic prepared output.

**Report regeneration and S3 publication never call the model.** This summary is
currently a separate run deliverable. It is not embedded or automatically uploaded
by metahopper-live. Share its HTML/Markdown and evidence files separately when
needed. The original three-tab report continues to work without model access.

## Protocol references and validation

The implementation follows the
[OpenAI Responses API](https://developers.openai.com/api/reference/resources/responses/methods/create)
and [Anthropic Messages API](https://platform.claude.com/docs/en/api/messages/create).
Protocol tests use a local HTTP stub for all three adapters. Scientific regressions
check missing scores, stale/failed pathways, component unions, bounded requests,
cache invalidation, evidence references and escaped model text. No paid model or
live client dataset is used in these tests.
