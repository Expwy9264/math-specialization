# 数学专攻

本仓库是一个私有纯数学研究仓库。当前任务是 **问题 M：联合数值域凸体与谱矩凸体的线性矩阵不等式描述**。

## 当前问题

完整定义见 `MATH-PROBLEM.md`。核心对象：

- \(K_{\mathrm J}(A_0,\dots,A_r)=\{(\operatorname{Tr}(\rho A_0),\dots,\operatorname{Tr}(\rho A_r)):\rho\succeq0,\operatorname{Tr}\rho=1\}\)；
- \(K_{\mathrm M}^{(2)}(A)=\operatorname{conv}\{(\lambda,\lambda^2):\lambda\in\sigma(A)\}\)；
- \(K_{\mathrm N}(A)=[\lambda_{\min}(A),\lambda_{\max}(A)]\)。

研究这些凸体的显式线性矩阵不等式（LMI）描述及最小尺寸，特别是 5-局部矩阵在 \((\mathbb C^2)^{\otimes n}\) 上是否有 \(2^{o(n)}\) 规模的显式描述。

## 新对话的启动方式

1. 使用 DSH 的 **OpenAI GPT-6.3 / GPT-6.3 Astra**（reasoning 选 `max`）。
2. 工作目录设为仓库根目录（本地文件夹名为 `数学专攻`）。
3. 开启 Goal 模式；如果需要多代理协作，开启 Agent Teams。
4. 把 `MATH-PROMPT.md` 的正文粘贴到新对话。

## 自动同步

每个检查点执行并核对：

```text
git pull --rebase origin main
git add -A
git commit -m "checkpoint: ..."
git push origin main
git ls-remote origin refs/heads/main
```

本地 clone 已配置 `.githooks/post-commit`，每次 commit 后会自动推送到 `origin/main`；仍然需要验证远端 SHA。不要强推或提交密钥。

## 目录

- `MATH-PROBLEM.md`：问题 M 的完整定义。
- `MATH-PROMPT.md`：新对话专用提示词。
- `AGENTS.md`：工作区规则。
- `BREAKTHROUGH/PROBLEM/`：新结果的落点。

本仓库为私有研究仓库；不要向公共平台发布未发表证明或完整草稿。
