import { readFileSync, writeFileSync } from "node:fs";
import { dirname, resolve } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const repo = resolve(here, "../..");
const generatedAt = new Date().toISOString();
const reportPaths = [
  "reports/hx308-ecgsmm/report-1-beginner-roadmap.md",
  "reports/hx308-ecgsmm/report-2-omics-and-innovation.md",
  "reports/hx308-ecgsmm/report-3-technical-workflow.md",
];
const readRepo = (path) => readFileSync(resolve(repo, path), "utf8").trim();

function parseTsv(text) {
  const [headerLine, ...lines] = text.trim().split(/\r?\n/);
  const headers = headerLine.split("\t");
  return lines.filter(Boolean).map((line) => {
    const values = line.split("\t");
    return Object.fromEntries(headers.map((header, index) => [header, values[index] ?? ""]));
  });
}

function appendOnce(path, marker, addition) {
  const absolute = resolve(repo, path);
  const current = readFileSync(absolute, "utf8");
  if (!current.includes(marker)) writeFileSync(absolute, `${current.trimEnd()}\n${addition}\n`, "utf8");
}

const inventoryPath = "references/hx308_ecgsmm_sources.tsv";
const searchLogPath = "references/hx308_ecgsmm_search_log.md";
const references = parseTsv(readRepo(inventoryPath)).sort((a, b) => Number(b.year) - Number(a.year) || a.source_id.localeCompare(b.source_id));
const sources = [
  ...reportPaths.map((path, index) => ({ id: `report_${index + 1}`, label: `报告${index + 1}源文件`, path })),
  { id: "literature_inventory", label: "HX-308 ecGEM 文献证据清单", path: inventoryPath },
  { id: "search_log", label: "文献检索记录与限制", path: searchLogPath },
];


function tableCells(line) {
  return line.trim().replace(/^\|/, "").replace(/\|$/, "").split("|").map((cell) => cell.trim());
}

const reportTables = [];
const reportDatasets = {};
const reportBlocks = reportPaths.flatMap((path, reportIndex) => {
  const lines = readRepo(path).split(/\r?\n/);
  const blocks = [];
  let tableIndex = 0;
  let segmentStart = 0;
  let cursor = 0;
  while (cursor < lines.length - 1) {
    const isHeader = lines[cursor].trim().startsWith("|");
    const isDivider = /^\|(?:\s*:?-{3,}:?\s*\|)+\s*$/.test(lines[cursor + 1].trim());
    if (!isHeader || !isDivider) { cursor += 1; continue; }
    const before = lines.slice(segmentStart, cursor).join("\n").trim();
    if (before) blocks.push({ id: "report_" + (reportIndex + 1) + "_text_" + (tableIndex + 1), type: "markdown", body: before, sourceId: "report_" + (reportIndex + 1) });
    const headers = tableCells(lines[cursor]);
    const rows = [];
    cursor += 2;
    while (cursor < lines.length && lines[cursor].trim().startsWith("|")) {
      const values = tableCells(lines[cursor]);
      rows.push(Object.fromEntries(headers.map((_, columnIndex) => ["c" + columnIndex, values[columnIndex] ?? ""])));
      cursor += 1;
    }
    tableIndex += 1;
    const tableId = "report_" + (reportIndex + 1) + "_table_" + tableIndex;
    reportDatasets[tableId] = rows;
    reportTables.push({
      id: tableId,
      title: "报告" + (reportIndex + 1) + "结构化表 " + tableIndex,
      subtitle: headers.join(" · "),
      dataset: tableId,
      density: "dense",
      sourceId: "report_" + (reportIndex + 1),
      source: { id: tableId + "_sql", label: "报告" + (reportIndex + 1) + "表 " + tableIndex + " 投影查询", path, query: { engine: "markdown-table", sql: "SELECT * FROM " + tableId, description: "从版本控制的 Markdown 表解析为语义表。" } },
      columns: headers.map((label, columnIndex) => ({ field: "c" + columnIndex, label, type: "text" })),
    });
    blocks.push({ id: tableId + "_block", type: "table", tableId, sourceId: "report_" + (reportIndex + 1) });
    segmentStart = cursor;
  }
  const after = lines.slice(segmentStart).join("\n").trim();
  if (after) blocks.push({ id: "report_" + (reportIndex + 1) + "_text_final", type: "markdown", body: after, sourceId: "report_" + (reportIndex + 1) });
  return blocks;
});

const artifact = {
  surface: "report",
  manifest: {
    version: 1,
    surface: "report",
    title: "HX-308 酶约束基因组规模代谢模型：三报告研究集",
    description: "面向初学者与技术实施的路线、组学证据、创新边界和完整建模方案。",
    generatedAt,
    charts: [{
      id: "supplement_priority",
      title: "数据接入与补测行动优先级",
      subtitle: "P0/P1/P2 是建模优先级；分值 1–5 是项目决策量表，不是实验效应量。",
      headerMarkdown: "优先级综合考虑对 **GPR/生物量冻结、ecGEM 可识别性、边界条件和独立验证** 的边际价值；同分项目可并行。已有数据的接入和新增实验在同一图中明确标注。",
      intent: "comparison",
      question: "现有、即将到位和待补数据应按什么顺序进入 HX-308 模型？",
      rationale: "横向排序更便于比较各类数据的边际价值。",
      type: "horizontalBar",
      dataset: "supplement_priority",
      sourceId: "report_3",
      source: { id: "supplement_priority_sql", label: "数据行动优先级决策量表生成查询", query: { engine: "manual-sql", sql: "SELECT data, priority, tier, reason FROM report_planning_rubric ORDER BY priority DESC", description: "报告三的项目规划量表；不是实验测量。" } },
      encodings: {
        x: { field: "data", type: "ordinal", label: "数据" },
        y: { field: "priority", type: "quantitative", label: "优先级", format: "number" },
        color: { field: "tier", type: "nominal", label: "层级" },
        tooltip: [
          { field: "data", type: "text", label: "数据" },
          { field: "priority", type: "quantitative", label: "优先级" },
          { field: "reason", type: "text", label: "主要用途" },
        ],
      },
      xAxisTitle: "优先级（5 = 最高）",
      valueFormat: "number",
      layout: "full",
      maxRows: 10,
      surface: { viewMode: "both", showControls: true },
    }],
    tables: [{
      id: "literature_table",
      title: "可追溯核心文献清单",
      subtitle: `共 ${references.length} 条；检索日期 2026-07-16。`,
      dataset: "literature",
      density: "dense",
      sourceId: "literature_inventory",
      source: { id: "literature_inventory_sql", label: "文献库存 TSV 投影查询", path: inventoryPath, query: { engine: "tsv-sql", sql: "SELECT source_id, year, title, system, evidence_type, relevance, doi_or_url FROM hx308_ecgsmm_sources ORDER BY year DESC", description: "对版本控制 TSV 文献库存进行列投影。" } },
      columns: [
        { field: "source_id", label: "ID", type: "text" },
        { field: "year", label: "年份", type: "number" },
        { field: "title", label: "题名", type: "text" },
        { field: "system", label: "体系", type: "text" },
        { field: "evidence_type", label: "证据类型", type: "text" },
        { field: "relevance", label: "对本项目用途", type: "text" },
        { field: "doi_or_url", label: "DOI / URL", type: "text" },
      ],
    }, ...reportTables],
    sources,
    blocks: [
      {
        id: "cover",
        type: "markdown",
        body: "# HX-308 酶约束基因组规模代谢模型：三报告研究集\n\n**技术摘要。** HX-308 已具备启动株系特异基础 GEM 的数据基础；已有 `13C` 应在 ecGEM 前完成反应组映射和实验级 calibration/benchmark/independent-validation 角色登记。条件特异 ecGEM 最值得新增的是同条件定量蛋白组、胞外交换速率、菌体组成和总蛋白；只有现有 tracer/条件辨识度不足时才补做新 `13C`。2025 年已有裂殖壶菌 ecGEM，2022 年已有 ATAC-GEM 先例，因此推荐创新主线是：HX-308 全长校正基因结构 + 阶段脂质生物量 + 不确定性感知酶约束 + CAGE/ATAC 调控先验 + 动态发酵和独立实验验证。\n\n报告集包含三份可单独阅读的报告；结论对应检索日期 **2026-07-16**，投稿前应更新检索。",
      },
      {
        id: "priority_context",
        type: "markdown",
        body: "## 最重要的数据行动\n\n下图是项目规划量表，不代表数据质量或已观察效应。先接入已有 `13C`、即将到位的全长转录组和脂质组；再优先补同条件定量蛋白组、胞外交换率、菌体组成和总蛋白。`13C` 只有来自独立 MID/tracer/条件/实验时才能作为独立验证。",
        sourceId: "report_3",
      },
      { id: "priority_chart", type: "chart", chartId: "supplement_priority", layout: "full", sourceId: "report_3" },
      ...reportBlocks,
      {
        id: "evidence_note",
        type: "markdown",
        body: "## 文献证据与使用说明\n\n下表优先收录 HX-308/同保藏株、近缘破囊壶菌模型、权威方法和原始多组学研究。它不是引用计量学意义上的完整系统综述；检索式和限制见来源面板。数据行动优先级是决策量表，不是实验数值或文献效应量。",
        sourceId: "search_log",
      },
      { id: "literature_block", type: "table", tableId: "literature_table", sourceId: "literature_inventory" },
    ],
  },
  snapshot: {
    version: 1,
    generatedAt,
    status: "ready",
    datasets: {
      literature: references,
      ...reportDatasets,
      supplement_priority: [
        { data: "审计已有 13C 全套资料", priority: 5, tier: "P0", reason: "ecGEM 前完成反应组与实验级角色" },
        { data: "接入即将到位全长转录组", priority: 5, tier: "P0", reason: "冻结 ORF、GPR、分子量与 kcat 输入" },
        { data: "接入即将到位脂质组", priority: 5, tier: "P0", reason: "冻结阶段脂质 biomass 与产物" },
        { data: "同条件定量蛋白组", priority: 4, tier: "P1", reason: "单酶容量与条件特异 ecGEM" },
        { data: "胞外摄取/分泌速率", priority: 4, tier: "P1", reason: "交换边界与发酵校准" },
        { data: "阶段菌体大类组成与总蛋白", priority: 4, tier: "P1", reason: "biomass 与总酶池" },
        { data: "off-gas / OUR / CER / kLa", priority: 3, tier: "P1", reason: "氧边界与动态模型" },
        { data: "关键酶 kcat/酶活", priority: 2, tier: "P2", reason: "高敏感参数校准与独立验证" },
        { data: "更多 ATAC/CAGE 条件", priority: 1, tier: "P2", reason: "调控层扩展；不阻塞 ecGEM" },
        { data: "新增 13C tracer/条件（条件性）", priority: 1, tier: "P2", reason: "仅现有数据辨识度不足时补做" },
      ],
    },
  },
  sources,
};

writeFileSync(resolve(here, "artifact.json"), `${JSON.stringify(artifact, null, 2)}\n`, "utf8");
writeFileSync(resolve(here, "README.md"), `# HX-308 ecGEM 三报告研究集\n\n- \`hx308-ecgsmm-report.html\`：可离线浏览的完整报告集。\n- \`report-1-beginner-roadmap.md\`：新手路线和数据用途。\n- \`report-2-omics-and-innovation.md\`：多组学先例和创新边界。\n- \`report-3-technical-workflow.md\`：技术工作包、质量门禁和实验闭环。\n- \`artifact.json\`：canonical report artifact。\n\n重建：先运行 \`node build-artifact.mjs\`，再运行 build-report skill 的 \`deliver_portable_artifact.mjs\`。\n`, "utf8");
appendOnce("reports/README.md", "hx308-ecgsmm/", "\n## 当前报告\n\n- `hx308-ecgsmm/`：HX-308 ecGEM 三报告研究集，含离线 HTML、canonical artifact、源报告与重建脚本。");
appendOnce("CHANGELOG.md", "HX-308 ecGEM 三报告研究集", "- 增加 HX-308 ecGEM 三报告研究集、可追溯文献库存、检索记录及可重建的离线 HTML 报告。");
