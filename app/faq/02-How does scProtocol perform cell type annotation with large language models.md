This platform performs AI-powered cell annotation by **adopting and modifying selected functions from the open-source R package <a href="https://github.com/ZhangLab-Kiz/DeepCellSeek" target="_blank">DeepCellSeek</a> as custom functions**. The workflow is designed around a simple idea: instead of annotating cells by hand, we let state-of-the-art large language models (LLMs) read each cluster's marker genes and assign biologically meaningful cell type names, based on their extensive built-in knowledge of cell biology and the Cell Ontology.

The annotation process works as follows:

1. **Marker extraction.** For every cell cluster identified in your single-cell data, the top marker genes (by default, the top 10) are extracted and formatted into a structured prompt that includes the species and tissue context.
2. **LLM inference.** The prompt is sent to one of four supported LLM backends. The model is instructed to return exactly one standardized cell type name per cluster, with no extra text.
3. **Result parsing.** Responses are parsed, validated against the expected number of clusters, and returned as named annotation vectors ready for downstream analysis.

Under the hood, the platform implements the **two annotation modes of DeepCellSeek**:

- **Free API Gateway mode.** Annotation requests are submitted to the DeepCellSeek central gateway, which routes them to leading models (e.g., Gemini, Kimi) without requiring any API key — a zero-cost, zero-configuration option. At present, `gemini-2.5-flash` and `kimi-k2.6` belong to this mode.
- **Local Direct API mode.** Requests are sent directly to the model provider's official API using standard HTTP calls with your own API key, giving you full control, privacy, and flexibility. At present, `deepseek-v4.1-flash` and `deepseek-v4-pro` belong to this mode.

Accordingly, the four models offered on this platform are divided into two groups: two are accessed through the free gateway, while the other two are called directly and require you to supply your own API key. In both modes, the platform performs automatic batching, retrying, and response-length validation to ensure robust and reliable annotations.

