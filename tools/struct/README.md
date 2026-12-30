# tools/struct — 结构侧脚本

这几个脚本只依赖公开坐标（RCSB）与公开的 P 型/基因型参照，不含任何临床序列或本地私有数据，可直接在公开仓库运行。

| 脚本 | 用途 |
|---|---|
| `r4_l1_receptor_matrix.py` | 第四册 L1：轮状 VP8*–HBGA 受体谱矩阵。读 `analysis/hbga_complex_survey.json`，逐条取 RCSB 坐标，按「标题显式 P[x] → 序列 ≥90% → 记未定」定型，按「标题关键词 → 坐标糖链实读 → 组成不可分记待引文核定」定糖类，输出矩阵与明细 CSV。 |
| `list_glycans.py` | 把一份坐标里所有糖残基按链顺序读出来（判定糖类别的最硬证据，优于糖代码列表）。 |
| `noro_pdomain_inventory.py` | 诺如 P 域晶体全量盘点：文本检索 → 下载 → 一致率定基因型 → 记录 HBGA 糖 / 胆汁酸。 |
| `rare_noro_glycan_detail.py` | 罕见型别（GII.1/GII.13/GII.22）糖复合物明细：配体组成与 4 Å 接触残基。 |
| `map_gii13_contacts.py` | 把晶体接触残基经序列比对映射到本队列 VP1 编号，与 5LKG（GII.17）的 8 位点集比对重合度。 |
| `gate3d_fullpd_v2.py` | 完整 P 域叠合闸门：用序列比对给逐残基对应（不扫固定偏移），框架与位点 RMSD 分别输出。 |
| `prep_noro_selfdock.py` | 跨二聚体界面的糖位点受体准备（B 链重编号并入 A 链），供 Vina-Carb 自重对接。 |
| `noro_new_crystals.py` | 读 CIF 算新沉积晶体的接触残基与与参照的 P 域一致率。 |

运行：`python <script>.py`，工作目录默认脚本所在目录；仓库根可用环境变量 `HBGA_REPO` 指定。

脚本自检只跑公开参照（7 个 P 型晶体 + 少量 GII 参照），不接触任何私有序列。
