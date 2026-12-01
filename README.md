# 石科院化学反应工程开卷考试专用 · 离线助手

面向石科院化学反应工程课程，由个人维护，可用于复习、作业复算和课程允许使用离线工具的开卷考试。助手用本机程序计算有明确方程的题目，需要自由推导时检索课程资料，再调用 Ollama 中的 Gemma 4 并检查答卷。已覆盖的计算题、查资料和公式预览可离线运行。

## 安装与配置 Gemma

实测环境为 Apple M2 Mac、macOS、Python 3.15 和 Ollama 0.40.19。建议使用 Python 3.11 或更新版本。文字问答和数值工具只用 Python 标准库。

1. 从 [Ollama macOS 下载页](https://ollama.com/download/mac) 安装并打开 Ollama。保持默认本机接口 `127.0.0.1:11434`。也可以在单独终端运行 `ollama serve`。
2. 联网克隆仓库并下载 [Gemma 4 E4B](https://ollama.com/library/gemma4:e4b)。仓库分发助手源码、课程资料和题库，模型权重由 Ollama 下载。

   ```sh
   git clone https://github.com/baimo0001/ripp-reaction-engineering-offline.git
   cd ripp-reaction-engineering-offline
   ollama pull gemma4:e4b
   ollama list
   python3 -B "助手/助手.py" --检查
   ```

3. 在终端运行 `python3 -B "助手/助手.py"`。macOS 也可以用 `zsh "助手/启动反应工程助手.command"`。如需选择另一个已下载的本地模型，在启动时附加 `--模型 本地模型名`。

默认模型名和接口在 [助手.py](助手/助手.py) 中设置。Gemma 4 E4B 默认开启思考，首次请求的上下文在 Apple Silicon 上通常为 6144 token。对有依赖的大题保留完整题干，小问明确独立时可分问求解。模型初次加载和复杂推导的耗时取决于可用内存与题目。断网前可以用 `/预热` 验证本地模型能加载。

## Windows 安装与使用（未经验证）

1. 安装 Python 3.11 或更新版本、Git 和 Ollama，随后打开 Ollama。也可在单独的 PowerShell 窗口运行 `ollama serve` 并保持窗口开启。助手连接默认的本机地址 `127.0.0.1:11434`。[Python 下载](https://www.python.org/downloads/windows/) · [Git 下载](https://git-scm.com/install/windows) · [Ollama 下载](https://ollama.com/download/windows)
2. 在 PowerShell 联网下载项目和模型，再检查并启动。若系统使用 `python` 启动 Python，可用它替换下面的 `py -3`。

   ```powershell
   git clone https://github.com/baimo0001/ripp-reaction-engineering-offline.git
   cd ripp-reaction-engineering-offline
   ollama pull gemma4:e4b
   py -3 -X utf8 -B ".\助手\助手.py" --检查
   py -3 -X utf8 -B ".\助手\助手.py"
   ```

3. 单行题可直接输入。多行题或表格可保存为 UTF-8 编码的 `题目.txt`，在仓库目录的 PowerShell 运行以下命令。这里用文件读取代替 macOS 的 `/贴`。

   ```powershell
   py -3 -X utf8 -B ".\助手\助手.py" --问 (Get-Content -Raw -Encoding UTF8 ".\题目.txt")
   ```

图片题可在助手中输入 `/图模型 "C:/题图/题目.png"`，用 PNG 或 JPEG 和完整路径。若转录需要修正，先输入「取消」，再按上面的文本文件方式提交。使用 `/公式` 后，如果浏览器没有自动打开，可在资源管理器中打开助手打印的 HTML 路径。

## 使用

| 操作 | 用法 |
| --- | --- |
| 提问 | 直接粘贴题目。多行题、表格可先复制，再输入 `/贴`。 |
| 简答 | `/快` 加题目。填空按原编号作答，简答保留结论和关键理由。 |
| 查原解和资料 | `/原解 T03-03` 查看整理的作业解法，`/课件 V9.2-08` 查课件定位，`/查 停留时间分布` 检索。 |
| 本机计算 | `/解 平推流 n=2 k=0.4 c0=1.8 q=3 x=0.6`。另有 `/算`、`/积分` 和 `/回归`。 |
| 公式排版 | 得到答卷后输入 `/公式`，在默认浏览器打开本地排版。 |
| 图片题 | `/图模型 图片路径` 用本地 Gemma 转录，`/图 图片路径` 用可选的本机 OCR。先核对并编辑转录，再确认送入求解。 |

命令行也可以直接提问。

```sh
python3 -B "助手/助手.py" --问 '理想气体恒温恒压，3A→2P，入口 A 摩尔分数 0.9，求膨胀因子和 C_A/C_A0。'
```

题目按课程要求使用一元线性趋势线。其它命令和计算参数见 [使用说明](助手/使用说明.md)。需要 RapidOCR、PNG/JPEG 或 HEIC 配置时见 [本机题图识别配置](data/题图识别配置.md)。

## 数据与方法

Gemma 4 E4B 使用 Ollama 下载的原始权重。本项目的课程适配来自本地检索、提示词、确定性方程和校核规则，权重微调和训练样本数均为零。这里的开发用题是用于写规则、迁移算法、复算和验证的题。

| 数据 | 用途与位置 |
| --- | --- |
| 上课 PPT | 12 份授课课件 PDF，附页码索引，用于检索和课件例题复算。[课件目录](助手/课程资料) |
| 作业、开卷手册和课后题 | 教师参考的 13 道作业整理、手册要点、课后题解法摘要和校核规则，用于检索与开发。[数据来源和入口](data/数据说明.md) |
| 动态计算器中的题与变式 | 65 个算例和 9 个边界用例。题目以结构化文本保存，算法用 Python 实现，计算依据见下方链接。[题目](data/动态计算器题目与测试.json) · [算法说明](data/动态计算器算法.md) |
| 评测数据 | 430 条数值测试、23 条检索测试、3 套模拟卷、140 条历史自由推导题、历史模拟题和简答填空测试等。[测试数据目录](data) |

## 复现测试

```sh
python3 -B tests/check_offline.py
```

该命令核对本机算法、显式适用条件、检索和公式预览，执行期间无需 Ollama。三套模拟卷的题面和评分标准已公开，可用于逐题手工或模型复测。一部分历史留出题后来用来修复错误，当前属于回归测试。测试通过率反映所列样本和当时的答题路径。

## 许可

项目原创源码、文档和自编测试题使用 [MIT 许可证](LICENSE)。课程课件、教师来源材料及其中的第三方内容保留原署名和各自权利。Gemma、Ollama 及可选 OCR 模型遵循各自的条款。公式渲染所用 KaTeX 的许可在 [公式资源](助手/公式资源/LICENSE) 中。
