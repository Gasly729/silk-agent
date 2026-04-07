# SpidroinRepeatAgent 系统架构与开发进度

---

```mermaid
flowchart TB

    %% ============================================================
    %% 顶层：系统总控
    %% ============================================================
    subgraph OVERSIGHT ["🧠 SpidroinRepeatAgent System Oversight"]
        direction TB
        CTRL["Controller Agent<br/>路径选择 · 参数自适应 · 异常回退"]
    end

    %% ============================================================
    %% 输入
    %% ============================================================
    INPUT["📥 INPUT<br/>Multi-species .aa FASTA<br/>(NCBI / Local Genome)"]

    INPUT --> OVERSIGHT
    OVERSIGHT --> Pipeline

    %% ============================================================
    %% 核心流水线大容器
    %% ============================================================
    subgraph Pipeline ["══════ Spidroin Core Pipeline ══════"]
        direction TB

        %% --------------------------------------------------------
        %% Stage 1: QA & Region Definition
        %% --------------------------------------------------------
        subgraph S1 ["✅ Stage 1 — QA & Region Definition  ·  DONE"]
            direction TB
            V["✅ 1. Spidroin Validator<br/>─────────────────<br/>Length ≥ 500 aa filtering<br/>Low-complexity QC<br/>NTD/CTD motif profile"]
            RP["✅ 2. Region Parser<br/>─────────────────<br/>Sliding-window Shannon entropy<br/>+ GAPSQ enrichment score<br/>→ Define NTD / Repeat / CTD<br/>→ Slice pure Repeat Region"]
            V --> RP
        end

        S1_DATA[/"📄 pure_repeat_sequences.json<br/>+ per-sequence FASTA"/]
        S1 --> S1_DATA

        %% --------------------------------------------------------
        %% Stage 2: Discovery & Refinement
        %% --------------------------------------------------------
        subgraph S2 ["🔥 Stage 2 — Discovery & Refinement  ·  THE CORE HARD PART"]
            direction TB

            %% Discovery 三路并行
            subgraph DISC ["├── 3. Repeat Discovery (Parallel Tracks)"]
                direction LR
                DISC_A["✅ Dotplot<br/>(MVP Visual)<br/>──────────<br/>Midpoint 1500aa crop<br/>1:1 exact-match matrix<br/>window=10 diagonal smooth"]
                DISC_B["🟧 K-mer /<br/>Self-Correlation<br/>──────────<br/>SciPy signal correlation<br/>Autocorrelation peaks<br/>→ candidate period lengths"]
                DISC_C["⬜ Tandem Repeat<br/>Detector<br/>──────────<br/>T-REKS or similar wrapper<br/>→ candidate repeat blocks"]
            end

            INTEG["★ Integration<br/>Multi-algorithm candidate merging<br/>& voting"]
            DISC --> INTEG

            %% Boundary Refinement
            subgraph BR_BOX ["🔥├── 4. Boundary Refinement  ·  CRITICAL NEXT STEP"]
                direction TB
                BR_DP["DP Segmentation<br/>──────────<br/>Score = α·MSA_score<br/>+ β·Motif_anchor<br/>− γ·Length_penalty"]
                BR_MA["Motif-Aware Alignment<br/>──────────<br/>Poly-A linker rules<br/>GPGXX spacer rules"]
                BR_OPT["Local Consistency<br/>Optimization<br/>──────────<br/>📐 Coordinate refinement"]
                BR_DP --> BR_MA --> BR_OPT
            end

            INTEG --> BR_BOX
        end

        S2_DATA[/"📄 refined_repeat_units.json<br/>+ boundary coordinates"/]
        S2 --> S2_DATA

        %% --------------------------------------------------------
        %% Stage 3: Analysis & Output
        %% --------------------------------------------------------
        subgraph S3 ["⬜ Stage 3 — Analysis & Output  ·  TODO"]
            direction TB
            RT["⬜ 5. Repeat Typing<br/>──────────<br/>HDBSCAN clustering<br/>→ A/B/C subtypes"]
            ES["⬜ 6. Evidence Scoring<br/>──────────<br/>Consensus confidence<br/>Multi-evidence weighting"]
            RT --> ES
        end

        S3_DATA[/"📄 typed_architectures.json"/]
        S2_DATA --> S3
        S3 --> S3_DATA
    end

    %% ============================================================
    %% 最终输出
    %% ============================================================
    subgraph OUTPUTS ["� OUTPUTS  (data/processed)"]
        direction LR
        O1["Parsed JSON<br/>(coordinates)"]
        O2["Architecture Maps<br/>(R-Plot)"]
        O3["MSA & Consensus<br/>Sequences"]
        O4["Quality PDF<br/>Report"]
    end

    Pipeline --> OUTPUTS

    %% ============================================================
    %% 样式：颜色编码状态
    %% ============================================================

    %% 总控 — 橙底
    style OVERSIGHT fill:none,stroke:#ef6c00,stroke-width:2px,stroke-dasharray: 8 4
    style CTRL fill:#fff3e0,stroke:#ef6c00,stroke-width:2px

    %% 输入/输出 — 浅灰绿
    style INPUT fill:#e8f5e9,stroke:#43a047,stroke-width:2px
    style OUTPUTS fill:#f5f5f5,stroke:#616161,stroke-width:2px
    style O1 fill:#fff,stroke:#999
    style O2 fill:#fff,stroke:#999
    style O3 fill:#fff,stroke:#999
    style O4 fill:#fff,stroke:#999

    %% Stage 1 — 绿色 DONE
    style S1 fill:#e8f5e9,stroke:#2e7d32,stroke-width:2px
    style V fill:#c8e6c9,stroke:#2e7d32,stroke-width:2px
    style RP fill:#c8e6c9,stroke:#2e7d32,stroke-width:2px
    style S1_DATA fill:#e8f5e9,stroke:#43a047

    %% Stage 2 容器 — 橙色
    style S2 fill:#fff8e1,stroke:#e65100,stroke-width:3px

    %% Discovery 三路
    style DISC fill:none,stroke:#999,stroke-dasharray: 4 2
    style DISC_A fill:#c8e6c9,stroke:#2e7d32,stroke-width:2px
    style DISC_B fill:#ffe0b2,stroke:#ef6c00,stroke-width:2px,stroke-dasharray: 5 5
    style DISC_C fill:#f5f5f5,stroke:#9e9e9e,stroke-dasharray: 5 5
    style INTEG fill:#ffe0b2,stroke:#ef6c00,stroke-width:2px

    %% Boundary Refinement — 红色 CRITICAL
    style BR_BOX fill:#ffebee,stroke:#c62828,stroke-width:3px,stroke-dasharray: 8 4
    style BR_DP fill:#ffcdd2,stroke:#c62828,stroke-width:2px
    style BR_MA fill:#ffcdd2,stroke:#c62828,stroke-width:2px
    style BR_OPT fill:#ffcdd2,stroke:#c62828,stroke-width:2px
    style S2_DATA fill:#fff3e0,stroke:#ef6c00

    %% Stage 3 — 灰色 TODO
    style S3 fill:#fafafa,stroke:#9e9e9e,stroke-width:1px,stroke-dasharray: 5 5
    style RT fill:#f5f5f5,stroke:#9e9e9e,stroke-dasharray: 5 5
    style ES fill:#f5f5f5,stroke:#9e9e9e,stroke-dasharray: 5 5
    style S3_DATA fill:#f5f5f5,stroke:#9e9e9e,stroke-dasharray: 5 5

    %% Pipeline 总容器
    style Pipeline fill:none,stroke:#37474f,stroke-width:2px
```

**图例：**

- 🟩 **绿色实线** — `DONE`：Validator · Region Parser · Dotplot (MVP Visual)
- � **橙色虚线** — `NEXT`：K-mer / Self-Correlation · Integration
- 🟥 **红色粗虚线** — `CRITICAL`：Boundary Refinement（动态规划 + Motif 锚定 + 坐标精修）
- ⬜ **灰色虚线** — `TODO`：Tandem Detector · Repeat Typing · Evidence Scoring
