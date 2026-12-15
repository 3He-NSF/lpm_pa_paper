# CuFe₀.₉₆₅Ga₀.₀₃₅O₂の偏極中性子散乱非対称度

## 1. 目的・前提

ゼロ磁場の強誘電性非整合磁気相（FE-ICM phase）について、完全偏極中性子を用いたNSF/SF非対称度を計算する。

- Ga濃度：$x=0.035$
- 温度：$T=4\ \mathrm{K}$
- 対象反射：$\boldsymbol Q=(0.203,0.594,0.5)$（六方晶逆格子単位）
- 中性子量子化軸：$\hat{\boldsymbol P}\parallel c$
- 偏極子・解析器の偏極効率：100%
- 格子定数（近似）：$a=3.03\ \mathrm{Å}$、$c=17.1\ \mathrm{Å}$
- 純磁気散乱を仮定し、カイラル項は等量ドメインまたは両SFチャンネルの平均により消去する。
- 楕円率：$r=\mu_{ab}/\mu_c=0.895$（前回答で採用した仮定値。原著の定義と数値は未再確認）

## 2. 磁気構造と磁気散乱断面積

FE-ICM相を楕円型proper-screw磁気構造と仮定する。対象反射は

$$
\boldsymbol Q=(0,1,0.5)+(0.203,-0.406,0)
$$

と分解できる。面内らせん軸を $\hat{\boldsymbol x}\parallel \boldsymbol a^*-2\boldsymbol b^*$、$\hat{\boldsymbol z}\parallel c$、$\hat{\boldsymbol y}=\hat{\boldsymbol z}\times\hat{\boldsymbol x}$ とする。

共通の構造因子を省略し、磁気構造因子を

$$
\boldsymbol M=(0,r,i)^\mathrm{T}
$$

と規格化する。虚数単位 $i$ は面内磁気モーメントと$c$軸成分との90°の位相差を表す。

中性子磁気散乱に寄与するのは散乱ベクトルに垂直な成分のみである。

$$
\boldsymbol M_\perp=(\mathbf 1-\hat{\boldsymbol Q}\hat{\boldsymbol Q}^{\mathrm T})\boldsymbol M,
\qquad \hat{\boldsymbol Q}=\boldsymbol Q/|\boldsymbol Q|.
$$

量子化軸が$c$軸の場合、

$$
I_{\mathrm{NSF}}\propto |M_{\perp,z}|^2,
\qquad I_{\mathrm{SF}}\propto |\boldsymbol M_\perp|^2-|M_{\perp,z}|^2.
$$

非対称度を次式で定義する。

$$
A=\frac{I_{\mathrm{NSF}}-I_{\mathrm{SF}}}{I_{\mathrm{NSF}}+I_{\mathrm{SF}}}.
$$

## 3. 逆格子座標の直交座標変換

六方晶の逆格子基底間角は60°である。$g=4\pi/(\sqrt{3}a)$、$g_c=2\pi/c$ とすると、上記のらせん軸に沿う右手系では

$$
Q_x=-\frac{\sqrt{3}}{2}kg,\quad Q_y=(h+k/2)g,\quad Q_z=lg_c.
$$

したがって、対象反射について

$$
\boldsymbol Q\simeq(-1.232,1.197,0.184)\ \mathrm{Å}^{-1},
\qquad \hat{\boldsymbol Q}\simeq(-0.713,0.693,0.106).
$$

以下では $n_j=\hat Q_j$ とおく。

## 4. NSF/SF強度の計算

$$
I_{\mathrm{NSF}}=(1-n_z^2)^2+r^2n_y^2n_z^2,
$$

$$
I_{\mathrm{total}}=1-n_z^2+r^2(1-n_y^2),
$$

$$
I_{\mathrm{SF}}=I_{\mathrm{total}}-I_{\mathrm{NSF}}.
$$

したがって非対称度の一般式は

$$
\boxed{A=\frac{2[(1-n_z^2)^2+r^2n_y^2n_z^2]}{1-n_z^2+r^2(1-n_y^2)}-1}.
$$

## 5. 数値結果

| 量 | 計算値 |
|---|---:|
| NSF強度 | 0.981859 |
| SF強度 | 0.423128 |
| 全磁気散乱強度 | 1.404987 |
| NSF割合 | 69.88% |
| SF割合 | 30.12% |
| NSF/SF | 2.3205 |
| 非対称度 | **0.397677** |

完全偏極の条件では、非対称度は約0.4となる。

## 6. 磁気構造による比較

同じ反射位置・量子化軸での幾何学的比較を示す。

| 磁気構造 | 楕円率 | 非対称度 |
|---|---:|---:|
| $c$軸コリニア構造 | 0 | 0.9774 |
| 楕円型proper screw | 0.895 | 0.3977 |
| 円型proper screw | 1 | 0.3033 |

1/5-plateau相を$c$軸コリニア構造とする場合、有限の$L$成分によってわずかなSF散乱が生じる。厳密な比較には各磁気相固有の反射位置を使用すること。

## 7. 有限偏極度の補正

対称なスピン混合、透過率補正済み、カイラル項なしの条件下で、偏極子と解析器の偏極度をそれぞれ $P_p,P_a$ とすると、

$$
A_{\mathrm{obs}}=P_pP_a A_{\mathrm{ideal}}.
$$

## 8. Pythonによる再現計算

```python
import numpy as np

a, c = 3.03, 17.1
h, k, l = 0.203, 0.594, 0.5
r = 0.895
g = 4 * np.pi / (np.sqrt(3) * a)
gc = 2 * np.pi / c
Q = np.array([-np.sqrt(3)/2*k*g, (h+k/2)*g, l*gc])
n = Q / np.linalg.norm(Q)
M = np.array([0, r, 1j])
Mperp = M - n * np.dot(n, M)
I_NSF = abs(Mperp[2])**2
I_SF = np.sum(abs(Mperp[:2])**2)
A = (I_NSF - I_SF) / (I_NSF + I_SF)
print(I_NSF, I_SF, A)
```

## 9. 参考文献・注意事項

- T. Nakajima et al., *Phys. Rev. B* **79**, 214423 (2009). https://doi.org/10.1103/PhysRevB.79.214423 （前回答で挙げた文献。書誌情報、楕円率および対象組成への適用は原著で要確認。）
- 添付図は1/5-plateau相のデータであり、ゼロ磁場磁気構造を直接決定するものではない。
- 格子定数、楕円率および量子化軸は前回答の仮定を維持した。数値は丸め前の値で再計算したため、前回答とわずかに異なる。
- 単一カイラルドメインで片方のSFチャンネルのみを測定する場合は、カイラル項を含めた断面積が必要となる。
- 約0.4は上記モデルに基づく計算値であり、独立した実験的検証を意味しない。
