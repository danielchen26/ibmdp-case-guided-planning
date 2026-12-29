# Overleaf 上传说明（RSC Digital Discovery 投稿件）

这个包是自包含的：直接在 Overleaf 里 **New Project → Upload Project**，把整个 zip 丢进去就行，
不需要再补任何文件。已在本地把 `TEXMFHOME` 指向一个不存在的目录、从零编译过一遍，确认
`rsc.bst` 等文件都来自包内、不依赖某台机器上的私装样式。

## 内容

```
ibmdp-rsc-main.tex     正文（26 页）
ibmdp-rsc-ESI.tex      补充材料（44 页）
IB-MDP_paper.bib       参考文献库（正文引 49 条，补充材料引 4 条）
rsc.bst                RSC 参考文献样式 —— 不是 TeX Live 自带的，必须随项目走
figs/                  7 张图，全部是矢量 PDF
ibmdp-rsc-main.aux     ↘ 见下面"互相引用"，这两个不要删
ibmdp-rsc-ESI.aux      ↗
ibmdp-rsc-main.bbl     ↘ 本地 bibtex 跑出来的，第一次编译就能出正确的文献表
ibmdp-rsc-ESI.bbl      ↗   （Overleaf 自己也会重跑 bibtex，删掉也没关系）
check-xr-fallbacks.py  自检脚本，见下面"互相引用"最后一段
```

图片路径已从仓库里的 `../figs/` 改写为 `figs/`，这样项目根目录之外没有任何引用，Overleaf 才能找到图。

**文件名里还留着 "ESI" 字样**（`ibmdp-rsc-ESI.tex`），但文件**印出来的名字**已经全部是
"Supplementary Information (SI)"。只是文件名没跟着改，改它会牵动两个文件的互相引用、两个
`.aux`、`.bbl` 和这个包，风险大于收益；文件名不会出现在 PDF 里。

## 互相引用（已经不会再出 `??` 了）

正文和补充材料是**互相引用**的：正文里写"见 SI 的 Section S4"，补充材料里也回指正文的表号、
图号和公式号。这靠 `xr-hyper` 读对方的 `.aux` 文件实现。

**原来的问题**：只要对方的 `.aux` 不在编译目录里（比如只编译其中一个文件，或者点了 Overleaf
的 "Clear cached files"），这些引用就会在 PDF 里印成 `??`，而 LaTeX **不报错**。Table S2 的
表头就这样变成过 `(Table ??, Fig. ??)`。

**现在的做法**：两个文件的导言区各自登记了对方的编号（`\xrfb{标签}{编号}`）。对方的 `.aux`
在，就用真值；不在，就印登记的编号，同时在 log 里留一条 `ibmdp-xr` 警告。已验证：把
`ibmdp-rsc-main.aux` 整个删掉、单独编译补充材料，出来的 PDF 和完整编译**逐字节相同**，
44 页，零个 `??`。所以现在任何编译顺序都不会印错编号。

**登记表自己也会被核对。** 用登记值顶替 `??` 有个副作用：LaTeX 原来那句
"There were undefined references" 也一起被压掉了，于是"登记值过期"这种情况就没人喊了。所以
两个文件在**对方 `.aux` 在场时**会反过来核对一遍：登记值和对方实际编号不一致，log 里就出
`Registered fallback for ... but the peer .aux now says ...`。正常的两文件编译现在自己就能
发现登记表过期，不用光靠记得去跑脚本。已在真文件上试过：故意把一个登记值改错，编译立刻警告，
而印出来的编号仍然是**正确**的那个。

推荐顺序仍然是先 ESI 再 main（这样 log 里连警告都没有），但不是必须的：

1. **Menu → Main document** 选 `ibmdp-rsc-ESI.tex`，Recompile。
2. 切回 `ibmdp-rsc-main.tex`，Recompile **两次**。

**唯一要留心的**：如果以后改动会让编号移位（加图、加表、加一节、换纸张），登记的编号就过期了。
在本地两个文件都重编译完之后跑一次

```
python3 check-xr-fallbacks.py
```

它会逐条核对登记值和实际编号，不一致就报 FAIL 并告诉你新值是什么。脚本比编译时的自检多管一件
事：如果某个标签在对方文件里被**改名或删掉**了，脚本会直接报 "not defined ... at all"。

顺带一句：这两条警告的文字里都**故意不写** `??` 两个字符，这样 `grep '??' *.log` 仍然是个可靠
的检测手段（之前的写法会让这个 grep 出几十个假阳性，恰恰是在你最需要它的时候）。

## 目前的编译状态（本地测得）

```
ibmdp-rsc-main   26 页   未定义引用 0   未定义文献 0   题注被截断 0   溢出行 0   报错 0   ?? 0   字体警告 0
ibmdp-rsc-ESI    44 页   未定义引用 0   未定义文献 0   题注被截断 0   溢出行 0   报错 0   ?? 0   字体警告 0
```

两个文件现在都是零警告。之前那条 `Font shape 'OMS/cmtt/m/n' undefined`（上一版 README 说它
"无害"）其实不无害，已经修掉了 —— 见下一节。

## 为什么加了 `lmodern` + `fontenc`

两个文件的导言区（main 第 18–19 行，SI 第 17–18 行）新增了：

```latex
\usepackage{lmodern}%
\usepackage[T1]{fontenc}%
```

不加的话，LaTeX 默认的 OT1 编码把 `\texttt{}` 里的下划线画成一条**线段**，而不是一个字符。
结果是：PDF 里看着有下划线，但**文字层里没有**——读者在 PDF 里搜不到、复制出来会变成空格。
本文一共 45 个带下划线的文件名/脚本名/Julia 变量名（`CNS_example/data/multitier.csv`、
`cns220_worker_synth.jl`、`terminal_condition` 之类），**全部**中招，而这些恰好就在 Data
availability 一节里、审稿人最可能复制去对照代码仓库的地方。加上 T1 之后 45 个全部可搜可复制。
同一处改动还顺手修掉了上面那条字体警告（它原来让补充材料里一段 Julia 代码的花括号变成了数学
体的大括号）。`lmodern` 提供配套的矢量字体，PDF 里不会出现点阵字体。

页数没变（26 / 44），也没有新的溢出行或被截断的题注，登记表也不用改——都核对过了。

## 一处你可能想在 Overleaf 里直接改的

**改成 A4。** 现在是美式 Letter（612×792 pt）。这一行在 main 是第 22 行、SI 是第 21 行：

```latex
\usepackage[margin=1in]{geometry}%
```

改成：

```latex
\usepackage[a4paper,margin=1in]{geometry}%
```

改完两个文件都要重编译。页码会变，所以要按上面的顺序再走一轮，**并且要重跑
`check-xr-fallbacks.py`**——换纸张有可能把某个图表挤到别的编号上去。

## 参考文献标题不用改

现在两个文件印的都是 "References"，这是对的。Digital Discovery 的作者指南里**没有**
"Notes and references" 这个说法（那是 RSC 另外几本刊的体例），所以**不要**加
`\renewcommand{\refname}{...}`。

## 补充材料叫 "SI" 而不是 "ESI"

正文里 34 处指向补充材料的地方、首页那条必须的 † 脚注、以及补充材料自己的标题，现在统一用
"Supplementary Information (SI)"。Digital Discovery 的作者指南通篇就是这个说法，"Electronic
supplementary information" 一次都没出现过（那是 RSC 另外几本刊的旧体例）。† 这个标记保持不变，
但 34 处正文标记改成了**上标**（`\textsuperscript{\dag}`）：原来是落在基线上的 †，和标题、脚注
自己那个上标 †、以及旁边的上标引文序号都不一致，看起来像打错了。

另外，两个 PDF 现在写了 `/Title` 和 `/Author`。以前是空的，读者的阅读器只能拿文件名当标题显示
——而文件名还是 `ibmdp-rsc-ESI`。现在补充材料的 PDF 标题就是
"Supplementary Information (SI) for ..."。

## 与已发布代码的对应关系

正文的 Data availability 声明钉的是
`https://github.com/danielchen26/ibmdp-case-guided-planning`，tag `v1.0.0`，commit `c56ba63`。
如果之后又往那个仓库推了东西，**不要**再说它是"本文所述的状态"——另打一个新 tag 并同步改这句话。

真实 CNS 队列是 Merck/MSD 的专有数据，不在公开仓库里，仓库里放的是分布匹配的合成替代数据。
