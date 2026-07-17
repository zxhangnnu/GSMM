# HX-308 四培养基 exchange 映射与 strict-draft smoke

## 结论

四种已确认可生长培养基均已建立有限、可审计的 exchange 接口，并在当前 strict B-supported draft 上完成工具/连通性 smoke。四个 growth task 都能求得正 biomass flux；这只说明当前网络在相应有限入口下连通，不能解释为生长速率预测、培养基组成反演或实验验证。

全套 17 个任务的状态为 4 `PASS`、13 `NOT_CONFIGURED`、0 `FAIL`、0 `ERROR`，因此 required gate 正确保持 `INCOMPLETE`。union/final draft 生成后必须原样重跑。

## 模型边界审计

- iVS1191 SHA256：`7dc70852cbdf9d2bf80ed214986c956e6e3cddb2ffd0f9e497b80ce28f9eb1be`。
- 当前 strict draft SHA256：`0fc854f781015129813439db9bb67ca62c3a2b3550579c7982b48fa87d193e74`。
- 两者各有 224 个 exchange，exchange ID 集合完全一致；224 个 exchange 都恰好关联一个边界代谢物。
- 四培养基共使用 42 个唯一 exchange；没有配置项缺失于 iVS1191 或 strict draft。
- 逐 exchange 的 reaction ID、边界 metabolite ID/name/formula/charge、化学计量系数及两模型 bounds 见 `ivs1191_exchange_inventory.tsv`。

## 配方和 flux bound 的分离

实验配方继续以 g/L 或 mg/L 保存在 `config/hx308_media_final_composition.tsv` 和 `config/hx308_media_recipes.tsv`。模型 bounds 单位为 mmol/gDW/h；没有把 g/L 直接换算为 uptake flux。

所有负向摄取下界都是有限值。四种培养基统一使用 glucose 下界 -10 作为连通性默认值，即使实验葡萄糖分别为 20、40 或 50 g/L；因此不同培养基的计算 flux 不可用于定量比较。O2 使用 -20；水和质子使用有限的 -1000 balancing cap。exchange 上界 1000 是允许分泌的有限上界，不是营养摄取上限。

## 培养基接口

| 培养基 | 配方解释 | exchange 数 | strict smoke biomass flux | 解释限制 |
|---|---|---:|---:|---|
| HX308_seed_v2 | glucose、MSG、铵/磷/硫及主要盐 presence mapping；B1/B6/B12 form proxy；4 g/L yeast extract bounded proxy | 42 | 0.566225245247 | trace salt hydrate/identity 问题单列；不是定量预测 |
| HX308_GPYS_GLC50 | glucose + tryptone/yeast-extract bounded nutrient budgets + sea-salt ion proxy | 42 | 0.285632483539 | 不声称 tryptone、yeast extract 或 sea salt 的精确组成 |
| HX308_SD_GLC40 | glucose + generic YNB-class defined core | 22 | 0.248344405810 | YNB 厂家/货号未知；不臆造具体产品配方，也未加入氨基酸补充 |
| HX308_YPD_GLC20 | glucose + peptone/yeast-extract bounded nutrient budgets | 42 | 0.285632483539 | 不声称 peptone 或 yeast extract 的精确组成 |

GPYS/YPD 的复杂氮源以 20 种标准氨基酸各 -0.05 表示，全部同时达到上限时总预算为 1.0 mmol/gDW/h；另设 inorganic-N -1 和各维生素 -0.001 的有限代理。seed 的 yeast-extract 氨基酸代理更窄，为各 -0.02、总预算 0.4；MSG 另以 glutamate -2 映射。上述值都是保守的 smoke defaults，不是由复杂原料质量浓度推导的真实摄取率。

## 未确定成分

seed 中 MnCl2、CoCl2 和 NiSO4 因水合形式不明且模型没有相应 exchange 而不映射；疑似 Na2MoO4 的文字身份和水合形式未确认，尽管模型存在 `EX_Mo_e`，仍故意不启用；浓硫酸不作为营养 exchange。Na2SO4、MSG、B1/B6/B12 形式以及 Zn/Cu/Fe 盐水合问题的具体处理记录在 `seed_medium_unresolved_components.tsv`。

## Smoke 判读护栏

四个 `PASS` 仅证明：任务 runner 能关闭其它摄取、应用有限 bounds、找到 `biomass` 目标并由求解器获得正通量。当前 biomass 是参考模型转移的 provisional equation；网络也尚非最终 union model。因此这些数值不能用于培养基优劣、最大生长率、营养限制或产物得率判断。
