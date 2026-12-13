# 计算合同与数学依据

## 母相作用与坐标

所有坐标为母相原胞的分数坐标。采用列向量，空间操作为 \(x\mapsto Rx+t\)，乘法为 \((R,t)(S,u)=(RS,t+Ru)\)。母相为三个选定的普通非磁 symmorphic primitive 群，故其空间群为 \(\mathbb Z^3\rtimes P\)。P1 的点部分为 \(\{I\}\)，P-1 为 \(\{I,-I\}\)，Pm-3m 的立方点群是 48 个带符号的置换矩阵。所有旋转和轴都是该设置下的无量纲整数矩阵。[国际晶体学联盟，直接晶格](https://dictionary.iucr.org/Direct_lattice) · [Bilbao \(O_h\) 字符表](https://www.cryst.ehu.es/cgi-bin/rep/programs/sam/point.py?num=32&sg=221)

Γ 的平移表示为单位。GM1 与 GM1+ 为平凡作用，P-1 的 GM1- 在反演下取负。立方 GM4- 的 \(D(R)=R\)，GM4+ 的 \(D(R)=\det(R)R\)。二者分别是极矢量、轴矢量的空间作用，轴矢量模型没有引入时间反演。以上表示都满足 \(D(RS)=D(R)D(S)\)。一维标量在实现中嵌入第一坐标轴，求解从该一维空间开始。目录中的群与表示由这些定义生成。[ISO Γ 标签](https://iso.byu.edu/isotut.pdf#page=15) · [IUCr 极矢量与轴矢量](https://www.iucr.org/what-we-do/education/pamphlets/teaching-crystallographic-and-magnetic-point-group-symmetry-using)

## Γ 的固定空间枚举

对非零序参量 \(v\)，其稳定子是 \(H_v=\{g:D(g)v=v\}\)。成员固定空间为 \(K_g=\ker(D(g)-I)\)。令 \(W=\bigcap_{g\in H_v}K_g\)，则 \(v\in W\) 且逐点固定 \(W\) 的群恰好是 \(H_v\)。理由是 \(H_v\) 中的每个元素固定交集，而固定 \(W\) 的每个元素固定其中的 \(v\)。

反过来，对由有限个 \(K_g\) 得到的任意非零交集 \(W\)，所有不逐点固定 \(W\) 的元素在 \(W\) 内只固定真子空间。有限个真子空间不能覆盖实向量空间，所以存在 \(v\in W\)，它的稳定子恰好为 \(H(W)\)。从整个表示空间出发，反复与每个 \(K_g\) 相交、去重即可得到全部非零交集。由 \(D(h)\operatorname{Fix}(H)=\operatorname{Fix}(hHh^{-1})\) 知道，可以按母群共轭去重而保持物理类别。

实现用整数行约束逐条施加 \(D(g)-I\) 的方程。平面用原始法向表示，直线用原始方向表示，同向或反向向量归为同一个数学对象。两个独立的平面约束相交用叉积，直线再受约束用点积。subgroups 中 restrict_by、gamma_subgroups 与 canonical_mask 分别对应交、稳定子枚举和共轭去重。运算为整数，既未按方向标签枚举答案，也未引入容差。[Stokes 等，Acta Cryst. A63，§§2.1–2.2 与式 (1)–(7)](https://iso.byu.edu/2007%20Stokes.pdf#page=3)

## 有理通用 k 的平移与反演

令 k 的三个分量在母相倒易原胞中表达，约分后分母的最小公倍数为 \(D\)，整数行向量 \(n=Dk\)。平移 \(t\) 的字符为 \(e^{2\pi i n\cdot t/D}\)。\(t\in\mathbb Z^3\) 中相位恒为 1 的核为
\(T=\{t:n\cdot t=0\bmod D\}\)。
设 \(d=\gcd(D,n_1,n_2,n_3)\)，则 \(T\) 的指数为 \(q=D/d\)。

phase_lattice 用两次 Bézout 列变换构造整系数幺模矩阵 \(U\)，使 \(nU=(g,0,0)\)。每个非平凡二列步骤的块矩阵为 \(\left(\begin{smallmatrix}x&-b/g\\y&a/g\end{smallmatrix}\right)\)，其中 \(a x+b y=g\)，故行列式为 1。在 \(U\) 坐标中，第一分量必须是 \(q\) 的整数倍，后二分量自由，核基为 \(U\operatorname{diag}(q,1,1)\)。另一次 Bézout 给出 \(g x+D y=d\)，所以 \(t_0=xU_1\) 的相位残数为 \(1/q\)。将 n 分量约至模 \(D\) 的非负代表不改变字符。

全域使用整型 int64。输入整数上限为 \(10^9\)，\(D\le4096\)。两次三维列变换产生的系数在 \(O(D^2)\) 内，核的第一列和相位代表在 \(O(D^3)\) 内。已给出明确的输入拒绝边界，未靠浮点误差区分相位或整除。

P1 的物理实表示 GP1GQ1 由一对共轭平移字符组成。P-1 的 GP1 也有二维实表示，在复坐标 \(z\) 中可写成平移 \(z\mapsto \zeta^r z\) 和带平移的反演 \(z\mapsto \zeta^r\bar z\)，\(\zeta=e^{2\pi i/q}\)。在 \(q\ge3\) 的通用相位上，非零 \(z\) 仅被零相位平移固定，反演固定条件为 \(2\arg z=2\pi r/q\pmod{2\pi}\)。每个反演残数给出一条实直线，一般方向的群仅有 \(T\)。母相平移把 \(r\) 改为 \(r+2s\)，反演把 \(r\) 改为 \(-r\)，所以奇 \(q\) 只有一类反演，偶 \(q\) 则有奇、偶两类。subgroups 中 rational_subgroups 输出由 \(r=0\)（或另加 \(r=1\)）以及无反演的一般角度代表的全部类别。程序无需近似计算相位角、正弦或余弦。

## 仿射对照与适用边界

原始输出的 SHOW ELEMENTS 已在母相分数坐标中给出。其传统单胞基 \(B\) 张成的格必须连同中心化向量 \(B c\) 一起使用。对候选和原始的平移格，逐检查生成向量的包含，并使用相同指数推出相等。比较 \((S,p)(R,t)(S,p)^{-1}\) 时，旋转为 \(SRS^{-1}\)，平移为 \(St+(I-SRS^{-1})p\)。验证器以原始完整平移格取模。枚举母群旋转和有限平移商中的代表可查明母群中的全部可能共轭；匹配要求完整类别双射、每类完整操作集合、固定维数及平移指数均一致。

核验条件包括群闭包、逆元、晶格不变性、相位条件、平移格指数、Γ 固定维数、总指数和双射。不适用项包括连续 k、磁对称、非原胞母群、耦合表示及依赖能量或振幅的物理量，因为本轮构造只处理给定表示的有限稳定子。无浮点容差。正反例与实际运行见验证报告。[SHOW ELEMENTS 约定](https://iso.byu.edu/isotropy_doc.php#sh%20ele) · [IUCr 中心化平移约定](https://dictionary.iucr.org/Centred_lattice)
