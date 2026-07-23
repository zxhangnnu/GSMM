# Protocols

保存文献检索、数据获取、模型重建、参数整理、训练、验证和发布的可重复操作协议。

- [`generic-gsmm-reconstruction.md`](generic-gsmm-reconstruction.md)：Stage 1 非模式物种 GSMM 主协议；按“物种与菌株 → 真核/原核 → 目标产物/表型 → 产物类别与路线”确定重点模块，再由智能体检索亲缘、通用质量和功能专家模型，学习 `template × subsystem × attribute` 能力，整合基因/酶/GPR/代谢物/反应/方向/区室证据，并在化学、网络安全和正负表型约束下输出证据完整重建与模拟合格模型。
- [`stage1-comparative-build-and-ablation.md`](stage1-comparative-build-and-ablation.md)：Stage 1 方法学验证执行协议；规定传统端到端和候选池匹配基线、现代多模板对照、累积模型、full-minus-one 消融、分层 benchmark、防泄漏划分、注释缓存复用、资源调度、统一验证和统计成功判据，可直接交给新的构建对话一次性执行。
- [`generic-ecgsmm-construction.md`](generic-ecgsmm-construction.md)：Stage 2 ecGSMM 主协议；在模拟合格 GSMM 上建立可追溯的酶容量层。
- [`hx308-ecgsmm-master-plan.md`](hx308-ecgsmm-master-plan.md)：HX-308 从数据接收到 `iHX308-GEM`、`eciHX308`、条件模型和动态扩展的完整建设路线。
- [`ihx308-v0.2-evidence-evolution-build.md`](ihx308-v0.2-evidence-evolution-build.md)：从冻结的 v0.1 工程基线到历史 v0.2 三层 bundle 的证据、网络补全、参考模型、评分和 QA 执行记录；后续重建以新的 Stage 1 双模型层协议为准。
- [`hx308-data-intake.md`](hx308-data-intake.md)：HX308 数据文件、样本和实验元数据接收要求；其中后续阶段的可选数据不构成 Stage 1 前置条件。
