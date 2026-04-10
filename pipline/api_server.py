"""
SpidroinRepeatAgent API Server
用法：
    pip install fastapi uvicorn python-multipart
    cd pipline
    uvicorn api_server:app --host 0.0.0.0 --port 8000 --reload

端点文档：访问 http://localhost:8000/docs
"""

import logging
import os
import tempfile
import time
from collections import Counter
from typing import Optional

from fastapi import FastAPI, File, HTTPException, UploadFile
from fastapi.responses import JSONResponse
from pydantic import BaseModel

# 懒加载：只有收到请求时才 build_graph，避免启动慢
_graph = None


def get_graph():
    global _graph
    if _graph is None:
        from agent_graph import build_graph
        _graph = build_graph()
    return _graph


app = FastAPI(
    title="SpidroinRepeatAgent API",
    description=(
        "A LangGraph-based repeat unit identification system for spidroin proteins.\n\n"
        "Supports three independent discovery paths (k-mer spectral, "
        "tandem autocorrelation, dotplot diagonal), dynamic routing, "
        "UPGMA hierarchical clustering, and multi-format export (JSON / GFF3 / HTML)."
    ),
    version="1.0.0",
    contact={"name": "SpidroinRepeatAgent", "url": "https://github.com/Gasly729/silk-agent"},
)

# ── 请求/响应模型 ──────────────────────────────────────────


class SequenceRequest(BaseModel):
    sequence_id: str
    sequence: str

    class Config:
        json_schema_extra = {
            "example": {
                "sequence_id": "MaSp1_example",
                "sequence": "MSSSSAAAAAAGGYGGLGSQGAGRGGRGGYGGLGSQGASRGGQGGY",
            }
        }


class HealthResponse(BaseModel):
    status: str
    version: str
    graph_loaded: bool


# ── 端点实现 ──────────────────────────────────────────────


@app.get("/health", response_model=HealthResponse, tags=["System"])
def health_check():
    """服务健康检查 / Health check"""
    return {
        "status": "ok",
        "version": "1.0.0",
        "graph_loaded": _graph is not None,
    }


@app.post("/analyze/sequence", tags=["Analysis"])
def analyze_sequence(req: SequenceRequest):
    """
    分析单条氨基酸序列 / Analyze a single amino acid sequence.

    - **sequence_id**: Unique identifier for this sequence
    - **sequence**: Amino acid sequence string (uppercase, standard 20 aa)

    Returns the complete analysis state including repeat units,
    architecture type, confidence scores, and routing decisions.
    """
    from agent_graph import run_single_sequence

    seq = req.sequence.strip().upper()
    if len(seq) < 50:
        raise HTTPException(status_code=400, detail="Sequence too short (minimum 50 aa)")
    if len(seq) > 50000:
        raise HTTPException(status_code=400, detail="Sequence too long (maximum 50000 aa)")

    invalid_chars = set(seq) - set("ACDEFGHIKLMNPQRSTVWY")
    if invalid_chars:
        raise HTTPException(
            status_code=400,
            detail=f"Invalid amino acid characters: {invalid_chars}",
        )

    try:
        t0 = time.time()
        graph = get_graph()
        state = run_single_sequence(graph, req.sequence_id, seq)
        elapsed = round(time.time() - t0, 3)

        return JSONResponse(
            content={
                "sequence_id": state.get("sequence_id"),
                "seq_length": len(seq),
                "is_spidroin": state.get("is_spidroin"),
                "global_confidence": state.get("global_confidence"),
                "period_top1": (
                    state.get("merged_candidates", [{}])[0].get("period")
                    if state.get("merged_candidates")
                    else None
                ),
                "total_units": len(
                    [u for u in state.get("refined_units", []) if u.get("type") == "repeat_unit"]
                ),
                "architecture_type": state.get("repeat_types", {}).get("architecture_type", "NA"),
                "architecture_description": state.get("repeat_types", {}).get(
                    "architecture_description", ""
                ),
                "routing_log": state.get("routing_decisions", []),
                "errors": state.get("errors", []),
                "processing_time_s": elapsed,
                "_full_state_available": True,
                "repeat_types": state.get("repeat_types"),
                "unit_confidences": state.get("unit_confidences"),
                "region_confidence": state.get("region_confidence"),
            }
        )
    except Exception as e:
        logging.exception("Error in analyze_sequence")
        raise HTTPException(status_code=500, detail=f"Analysis failed: {str(e)}")


@app.post("/analyze/fasta", tags=["Analysis"])
async def analyze_fasta(file: UploadFile = File(...)):
    """
    批量分析 FASTA 文件 / Batch analyze a multi-FASTA file.

    Upload a `.fasta`, `.fa`, `.faa`, or `.aa` file.
    Returns results for all sequences plus a batch summary.

    File size limit: 10 MB (approximately 200–500 spidroin sequences)
    """
    from agent_graph import run_single_sequence
    from Bio import SeqIO

    contents = await file.read()
    if len(contents) > 10 * 1024 * 1024:
        raise HTTPException(status_code=413, detail="File too large (max 10 MB)")

    with tempfile.NamedTemporaryFile(mode="wb", suffix=".fasta", delete=False) as tmp:
        tmp.write(contents)
        tmp_path = tmp.name

    try:
        records = list(SeqIO.parse(tmp_path, "fasta"))
    except Exception as e:
        raise HTTPException(status_code=400, detail=f"Failed to parse FASTA: {e}")
    finally:
        if os.path.exists(tmp_path):
            os.unlink(tmp_path)

    if len(records) == 0:
        raise HTTPException(status_code=400, detail="No sequences found in FASTA file")
    if len(records) > 500:
        raise HTTPException(status_code=400, detail="Too many sequences (max 500 per request)")

    graph = get_graph()
    results = []
    t_total = time.time()

    for record in records:
        seq_id = record.id
        seq_str = str(record.seq).strip().upper()
        try:
            t0 = time.time()
            state = run_single_sequence(graph, seq_id, seq_str)
            results.append(
                {
                    "sequence_id": seq_id,
                    "seq_length": len(seq_str),
                    "is_spidroin": state.get("is_spidroin"),
                    "global_confidence_level": state.get("global_confidence", {}).get(
                        "level", "NA"
                    ),
                    "global_confidence_score": state.get("global_confidence", {}).get(
                        "weighted_total"
                    ),
                    "period_top1": (
                        state.get("merged_candidates", [{}])[0].get("period")
                        if state.get("merged_candidates")
                        else None
                    ),
                    "total_units": len(
                        [
                            u
                            for u in state.get("refined_units", [])
                            if u.get("type") == "repeat_unit"
                        ]
                    ),
                    "architecture_type": state.get("repeat_types", {}).get(
                        "architecture_type", "NA"
                    ),
                    "errors": state.get("errors", []),
                    "processing_time_s": round(time.time() - t0, 3),
                }
            )
        except Exception as e:
            results.append(
                {
                    "sequence_id": seq_id,
                    "seq_length": len(seq_str),
                    "error": str(e),
                }
            )

    valid = [r for r in results if r.get("is_spidroin")]
    arch_dist = dict(Counter(r.get("architecture_type", "NA") for r in valid))
    conf_dist = dict(Counter(r.get("global_confidence_level", "NA") for r in results))

    return JSONResponse(
        content={
            "summary": {
                "total": len(results),
                "is_spidroin_true": len(valid),
                "is_spidroin_false": len(results) - len(valid),
                "arch_distribution": arch_dist,
                "confidence_distribution": conf_dist,
                "total_processing_time_s": round(time.time() - t_total, 2),
            },
            "results": results,
        }
    )
