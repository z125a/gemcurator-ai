# GEMCurator-AI

[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![Tests](https://img.shields.io/badge/tests-59%20passed-brightgreen.svg)](#testing)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

通用 GEM (Genome-scale Metabolic Model) 反应级证据审计与 AI 辅助精修工具。

输入任意 SBML/JSON 格式的代谢模型，自动完成质量审计、问题检测、AI 修复建议、批量修复和对比验证。

## 核心特性

- **反应级证据审计** — 提取每个反应的 GPR、注释、证据来源
- **多维度质量检查** — 质量平衡、电荷平衡、blocked reactions、dead-end 检测
- **置信度评分** — 可配置权重的 0-1 综合评分
- **AI 辅助建议** — 规则引擎 + LLM (OpenAI/Anthropic) 双模式
- **数据库交叉验证** — KEGG EC number 匹配
- **热力学一致性** — Leak test + closed-model growth 检测
- **安全批量修复** — dry-run 预览 + 回归检测，绝不修改原模型
- **结构化报告** — Markdown 报告 + CSV 表格 + Diff 对比

## 设计原则

1. **不修改输入模型** — 只输出 QA/QC 表格和候选建议
2. **AI 仅作为 advisory review** — 不作为唯一证据
3. **模块化增量开发** — 每个模块独立运行、独立测试
4. **所有路径来自 YAML config** — 零硬编码路径
5. **每个模块有单元测试** — 59 个 pytest 用例

---

## 安装

```bash
# 基础安装
pip install -r requirements.txt

# 或使用 pyproject.toml（推荐）
pip install -e .

# 含开发依赖（pytest）
pip install -e ".[dev]"

# 含 AI 依赖（OpenAI/Anthropic）
pip install -e ".[ai]"
```

**环境要求：** Python ≥ 3.10, pip

---

## 快速开始

### 1. 配置模型路径

编辑 `config.yaml`：

```yaml
model:
  path: "/path/to/your_model.xml"  # 支持 .xml .json .yml .mat
```

### 2. 一键运行

```bash
python cli.py run-all --mock
```

约 20 秒完成，产出所有报告。

### 3. 查看结果

```bash
cat output/curation_report.md    # 人类可读报告
cat output/diff_report.md        # 修复对比
```

---

## CLI 命令参考

```bash
python cli.py <command> [options]
```

| 命令 | 说明 | 关键选项 |
|------|------|----------|
| `info` | 显示项目状态和输出文件 | |
| `extract` | M01: 提取证据清单 | |
| `qaqc` | M02: 质量检查 + 评分 | |
| `review` | M03: AI 审查建议 | `--mock`, `--max-reactions N` |
| `report` | M04: 生成汇总报告 | |
| `crossref` | M05: KEGG 交叉验证 | `--offline` |
| `fix` | M06: 批量修复 | `--dry-run`, `--apply`, `--min-confidence` |
| `diff` | M07: 修复前后对比 | |
| `consistency` | M08: 热力学一致性 | `--skip-leak-test` |
| `run-all` | 运行全流程 | `--mock` |
| `test` | 运行单元测试 | |

---

## 模块详情

### M01: Evidence Extractor

提取每个反应的证据信息，分类为 GENOMIC / ANNOTATED / GAP_FILL / EXCHANGE。

```bash
python cli.py extract
```

**输出：** `output/evidence_inventory.csv`

| 字段 | 说明 |
|------|------|
| reaction_id | 反应 ID |
| gpr_rule | 基因-蛋白-反应规则 |
| gene_count | 关联基因数 |
| evidence_level | 证据等级 |
| stoichiometry | 化学计量方程 |

---

### M02: QA/QC Scoring

多维度质量检查 + 可配置权重的置信度评分。

```bash
python cli.py qaqc
```

**输出：** `output/qaqc_report.csv`

**置信度权重（可在 config.yaml 中调整）：**

```yaml
modules:
  qaqc:
    weights:
      has_gpr: 0.35          # 有基因证据
      mass_balanced: 0.20    # 质量平衡
      charge_balanced: 0.10  # 电荷平衡
      not_blocked: 0.15      # 可承载通量
      no_dead_end: 0.10      # 无 dead-end 代谢物
      has_annotations: 0.10  # 有外部数据库注释
```

**Issue Severity 分级：**
- 🔴 CRITICAL — 质量不平衡 + 无基因证据
- 🟡 WARNING — blocked 或质量不平衡
- 🔵 INFO — dead-end 参与
- 🟢 OK — 无问题

---

### M03: AI Advisory Review

对 CRITICAL/WARNING 反应生成修复建议。

```bash
# 离线模式（规则引擎，无需 API key）
python cli.py review --mock

# 在线模式（需要 API key）
export OPENAI_API_KEY=sk-...
python cli.py review
```

**输出：** `output/ai_suggestions.csv`

> ⚠️ **ADVISORY ONLY** — 所有建议需人工验证后才能应用。

---

### M04: Report Generator

汇总 M01-M03 输出，生成人类可读的 Markdown 报告。

```bash
python cli.py report
```

**输出：** `output/curation_report.md`

---

### M05: Database Cross-Reference

通过 EC number 匹配 KEGG 数据库验证反应。

```bash
python cli.py crossref --offline   # 本地 EC 映射（快速）
python cli.py crossref             # 在线 KEGG API（需网络）
```

**输出：** `output/db_crossref.csv`

---

### M06: Batch Fix Applier

将高置信度修复应用到模型副本。

```bash
python cli.py fix --dry-run          # 预览（不保存）
python cli.py fix --apply            # 应用并保存
python cli.py fix --apply --min-confidence medium  # 放宽阈值
```

**安全保证：**
- ❌ 绝不修改原始模型
- ✅ 输出到 `output/iRpa_fixed.xml`
- ✅ 自动验证生长速率无回归

**输出：** `output/iRpa_fixed.xml` + `output/fix_diff_report.csv`

---

### M07: Diff Report

对比原始模型与修复后模型。

```bash
python cli.py diff
```

**输出：** `output/diff_report.md` + `output/diff_details.csv` + `output/flux_changes.csv`

**自动判定：**
- ✅ SAFE TO ACCEPT — 质量改善，无生长回归
- ❌ REJECT — 修复破坏了模型
- ⚠️ REVIEW NEEDED — 生长速率变化显著

---

### M08: Stoichiometric Consistency Check

检测网络级热力学问题。

```bash
python cli.py consistency                    # 完整检查（含 leak test）
python cli.py consistency --skip-leak-test   # 快速模式
```

**检查项：**
- Closed-model growth — 关闭所有交换后能否生长
- Unconserved metabolites — 只产生/只消耗的代谢物
- Leak test — 能否从无到有产生代谢物

**输出：** `output/unconserved_metabolites.csv` + `output/leak_test.csv`

---

## 项目结构

```
gemcurator-ai/
├── cli.py                       # 统一 CLI 入口
├── run_all.py                   # 全流程一键运行
├── config.yaml                  # 全局配置
├── pyproject.toml               # PyPI 打包配置
├── requirements.txt             # Python 依赖
├── modules/
│   ├── __init__.py
│   ├── logger.py                # 日志配置
│   ├── model_io.py              # 多格式模型加载
│   ├── m01_evidence_extractor.py
│   ├── m02_qaqc_scoring.py
│   ├── m03_ai_review.py
│   ├── m04_report_generator.py
│   ├── m05_db_crossref.py
│   ├── m06_batch_fix.py
│   ├── m07_diff_report.py
│   └── m08_consistency_check.py
├── tests/
│   ├── __init__.py
│   ├── conftest.py              # 共享 fixtures
│   ├── test_m01_evidence_extractor.py
│   ├── test_m02_qaqc_scoring.py
│   ├── test_m03_ai_review.py
│   ├── test_m05_db_crossref.py
│   ├── test_m06_batch_fix.py
│   ├── test_m08_consistency.py
│   └── test_model_io.py
├── .github/
│   └── workflows/ci.yml         # GitHub Actions CI
├── .gitignore
└── output/                      # 运行产物（gitignore）
```

---

## 测试

```bash
# 运行全部测试
python cli.py test
# 或
python -m pytest tests/ -v

# 运行特定模块测试
python -m pytest tests/test_m02_qaqc_scoring.py -v

# 带覆盖率
python -m pytest tests/ --cov=modules --cov-report=term-missing
```

**当前状态：** 59 tests, all passed, <1s

---

## 配置参考

完整 `config.yaml` 示例：

```yaml
project:
  name: "GEMCurator-AI"
  version: "0.1.0"

model:
  path: "../rpalustris-gem/models/iRpa_curated.xml"
  format: "sbml"  # sbml | json | yaml | mat (auto-detect if omitted)

output:
  base_dir: "output"
  evidence_table: "output/evidence_inventory.csv"
  qaqc_report: "output/qaqc_report.csv"
  ai_suggestions: "output/ai_suggestions.csv"

modules:
  evidence_extractor:
    extract_gpr: true
    extract_sbo: true
    extract_notes: true
    extract_miriam: true
    extract_subsystem: true

  qaqc:
    min_confidence: 0.3
    weights:
      has_gpr: 0.35
      mass_balanced: 0.20
      charge_balanced: 0.10
      not_blocked: 0.15
      no_dead_end: 0.10
      has_annotations: 0.10

  ai_review:
    provider: "openai"       # openai | anthropic
    model: "gpt-4o"
    max_reactions_per_batch: 20
    temperature: 0.2
```

---

## 支持的模型格式

| 格式 | 扩展名 | 说明 |
|------|--------|------|
| SBML | `.xml`, `.sbml` | 标准格式，推荐 |
| JSON | `.json` | COBRApy JSON 格式 |
| YAML | `.yml`, `.yaml` | COBRApy YAML 格式 |
| MATLAB | `.mat` | COBRA Toolbox 格式 |

---

## 典型工作流

```
┌─────────────┐
│  SBML Model │
└──────┬──────┘
       │
       ▼
┌──────────────┐     ┌──────────────┐     ┌──────────────┐
│  M01 Extract │────▶│  M02 QA/QC   │────▶│  M03 AI      │
│  证据清单    │     │  质量评分    │     │  修复建议    │
└──────────────┘     └──────────────┘     └──────┬───────┘
                                                  │
       ┌──────────────────────────────────────────┤
       │                                          │
       ▼                                          ▼
┌──────────────┐     ┌──────────────┐     ┌──────────────┐
│  M04 Report  │     │  M05 KEGG    │     │  M08 Consist │
│  汇总报告    │     │  交叉验证    │     │  一致性检查  │
└──────────────┘     └──────────────┘     └──────────────┘
                                                  │
                                                  ▼
                     ┌──────────────┐     ┌──────────────┐
                     │  M07 Diff    │◀────│  M06 Fix     │
                     │  对比报告    │     │  批量修复    │
                     └──────────────┘     └──────────────┘
```

---

## 验证结果（iRpa_curated 模型）

| 指标 | 值 |
|------|-----|
| 总反应数 | 227 |
| GPR 覆盖率 | 17.6% (40/227) |
| 质量平衡率 | 73.1% (166/227) |
| CRITICAL 反应 | 49 |
| Blocked 反应 | 44 |
| 平均置信度 | 0.531 |
| 修复成功数 | 14/14 |
| 修复后质量平衡改善 | +13 反应 |
| 生长速率回归 | 无 (0.1225 h⁻¹) |
| 热力学泄漏 | 无 |
| 单元测试 | 59 passed |

---

## 技术栈

| 工具 | 用途 |
|------|------|
| COBRApy | 约束基建模核心 |
| pandas | 数据处理 |
| NumPy | 数值计算 |
| PyYAML | 配置管理 |
| tqdm | 进度条 |
| requests | KEGG API |
| pytest | 单元测试 |
| OpenAI/Anthropic (可选) | LLM API |

---

## 开发

```bash
# 克隆并安装
git clone <repo>
cd gemcurator-ai
pip install -e ".[dev]"

# 运行测试
python -m pytest tests/ -v

# 添加新模块
# 1. 创建 modules/m09_xxx.py
# 2. 添加 tests/test_m09_xxx.py
# 3. 在 cli.py 中注册命令
# 4. 更新 README
```

---

## License

MIT License. 仅供学术研究使用。
