# skill 仓库

存放个人沉淀的可复用 skill 集合，每个 skill 一个子目录。

## 目录

| Skill | 说明 |
|---|---|
| [`topo-mosaic`](./topo-mosaic/) | 分幅地形图拼接：把按图幅号命名的扫描地形图自动纠偏、裁图廓、赋真实经纬度，拼成带坐标的正射底图（CGCS2000 地理坐标）；支持新旧两套图号（`F49G034021` / `F-49-66-20`）、300·400·600 dpi 混扫、缺幅自动透明 |

## 使用方法

把需要的 skill 子目录复制到 WorkBuddy 的 skills 目录即可：

- Windows：`C:\Users\<用户名>\.workbuddy\skills\`
- 复制后重新打开对话，skill 会自动加载

## 目录结构约定

每个 skill 子目录必须是自包含的，至少包含：

```
<skill-name>/
├── SKILL.md          # 必需，含 frontmatter（name/description 等）
├── scripts/          # 可选，脚本
└── references/       # 可选，参考文档
```

## 更新方式

在本地仓库目录执行：

```bash
git add -A
git commit -m "描述改动"
git push
```
