# 问题 M 纯数学任务

你是纯数学研究代理。工作目录应为本仓库根目录；如果你的初始目录不是本仓库根目录，先进入本工作区下的 `数学专攻` 目录。使用 GPT-6.3 Astra（reasoning 设为 max）；如界面支持，开启 Goal 模式。

先读取：

- `MATH-PROBLEM.md`
- `README.md`
- `AGENTS.md`

不要调用外部记忆，不要读取旧对话；只依据本仓库和本轮的数学推导。这是一个纯数学问题，只需要线性代数、谱理论、凸几何、实代数几何和线性矩阵不等式。

## 任务

解决 `MATH-PROBLEM.md` 中的 **问题 M**：

1. 对任意 Hermitian 矩阵 \(A_0,\dots,A_r\)，研究
   \[
   K_{\mathrm J}(A_0,\dots,A_r)
   =
   \{(\operatorname{Tr}(\rho A_0),\dots,\operatorname{Tr}(\rho A_r)):\rho\succeq0,\operatorname{Tr}\rho=1\}
   \]
   的谱体性、边界、极点和最小 LMI 描述尺寸；给出显式 LMI，或反例/下界。
2. 对
   \[
   K_{\mathrm M}^{(2)}(A)
   =
   \operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A)\}
   \]
   求显式 LMI 描述和最小尺寸，或给出反例/下界。
3. 对 5-局部矩阵族在 \((\mathbb C^2)^{\otimes n}\) 上，研究上述凸体是否具有 \(2^{o(n)}\) 规模的 LMI 描述；给出构造，或证明不存在。
4. 需要时考虑 \(K_{\mathrm N}(A)=[\lambda_{\min}(A),\lambda_{\max}(A)]\) 与 \(r=1\) 的退化情形。

这些是纯数学问题。所有“大小”都是 LMI 的矩阵阶数和辅助变量数的增长；不需要提供其他形式。允许使用线性代数、谱理论、凸几何、实代数几何、半正定规划对偶性、多项式和矩阵分析。

## 约束

- 只允许访问本仓库；除本仓库外，不得访问、读取、引用任何其他仓库（本地或远程）及其文件、分支、提交或资料。数学文献检索可以，但不得进入其他仓库。
- 只做当前问题 M；不要转去其他问题或泛泛文献综述。
- 不要用“没有找到小描述”代替不可能性证明；下界必须严格。
- 不要把有限数值实验、随机搜索或代理投票当成证明。
- 新结果放在 `BREAKTHROUGH/PROBLEM/`，不要覆盖 `MATH-PROBLEM.md`、`README.md`、`AGENTS.md` 或基线文件。
- 每个检查点报告结论、证明状态和 commit hash，然后自动继续；不要在读完问题、选定子问题或一个有限实验后停止。

## 如开启协作模式（Agent Teams）

- 主代理是唯一的 Git 提交和推送者；子代理不得 `git commit`、`git push`，只能在分配的独立目录写文件并报告路径。
- 最多开 2–3 条真正独立的线，例如 `K_J` 线、`K_M` 线、独立验证/反例线；不要重复同一搜索。
- 子代理的结果必须由主代理复核后再合并；多代理投票、并行报告和任务完成标记都不是证明。
- 主代理整合后按下一节提交、推送、核对远端 SHA。

## 自动同步（本对话强制要求）

每个检查点都执行并验证：

```text
git pull --rebase origin main
git add -A
git commit -m "checkpoint: ..."
git push origin main
git ls-remote origin refs/heads/main
```

`AGENTS.md` 中说明的 `post-commit` hook 会自动尝试推送，但仍须确认远端 SHA；推送失败不得假装成功。不要强推或提交密钥。

## 不停止规则

在问题 M 至少有一个完整的严格结论（显式描述、谱体分类、上界/下界或不可能的证明）之前，不要停在读完定义、选定对象、写出支撑函数、有限实验、一个 commit 或等待用户确认。可以并行少量独立攻击线，但避免重复劳动。每轮简短汇报、提交并推送后自动继续。
