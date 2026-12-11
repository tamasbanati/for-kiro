// Sztochasztika – képletgyűjtemény a vizsgafeladatokhoz
#set document(title: "Sztochasztika – képletgyűjtemény")
#set page(paper: "a4", margin: (x: 1.0cm, top: 0.9cm, bottom: 1.1cm), columns: 2,
  numbering: "1 / 1", number-align: center)
#set columns(gutter: 0.55cm)
#set text(lang: "hu", font: "New Computer Modern", size: 9.3pt)
#set par(justify: true, leading: 0.48em, spacing: 0.55em)
#set list(spacing: 0.5em, indent: 0.2em)
#show math.equation: set text(font: "New Computer Modern Math")
#set math.equation(numbering: none)
#show table: it => block(breakable: false, it)
#let ds(x) = math.display(x)
#let q(x) = text(size: 8.4pt, x)

#let accent = rgb("#1f4e8c")
#let soft = rgb("#eef3fb")
#show heading.where(level: 1): it => block(width: 100%, fill: accent, inset: (x: 5pt, y: 4pt),
  radius: 2pt, above: 0.9em, below: 0.55em, text(fill: white, weight: "bold", size: 10.5pt, it.body))
#show heading.where(level: 2): it => block(above: 0.75em, below: 0.4em,
  text(fill: accent, weight: "bold", size: 9.8pt, it.body))

#let box1(body) = block(breakable: false, width: 100%, fill: soft, stroke: (left: 2pt + accent),
  inset: (x: 6pt, y: 5pt), radius: 1pt, above: 0.5em, below: 0.5em, body)
#let tip(body) = text(size: 8.6pt, fill: rgb("#555"), [_#body _])

#let PP = math.bb("P")
#let EE = math.bb("E")
#let Var = math.op("Var")
#let Poi = math.op("Poi")
#let Bin = math.op("Bin")
#let Exp = math.op("Exp")
#let Geo = math.op("Geo")

#place(top + center, scope: "parent", float: true, block(width: 100%, below: 0.3em)[
  #align(center)[
    #text(size: 15pt, weight: "bold", fill: accent)[Sztochasztika – képletgyűjtemény a vizsgához] \
    #text(size: 9pt, fill: rgb("#555"))[Felsőbb matematika villamosmérnököknek · a 2023/24 és 2024/25 vizsgák és megoldásaik alapján]
  ]
])

= 1. Generátorfüggvény ($X in {0,1,2,...}$)

#box1[
$ g_X (z) = EE z^X = sum_(k=0)^infinity PP(X=k) z^k $
$ g(1)=1, quad g'(1) = EE X, quad g''(1) = EE X(X-1) $
$ PP(X=k) = (g^((k))(0))/(k!) $
$ Var X = g''(1) + g'(1) - g'(1)^2 $
]
- *Független összeg:* $g_(X+Y) = g_X dot g_Y$.
- *Véletlen tagszámú összeg* $S=sum_(i=1)^N X_i$ ($N$, $X_i$ függetlenek, $X_i$ azonos eloszlású):
#box1[$ g_S (z) = g_N (g_X (z)), wide EE S = EE N dot EE X quad "(Wald)" $]

#table(columns: (auto, 1fr, auto, auto), stroke: 0.4pt + rgb("#bbb"), inset: (x: 3.6pt, y: 4.6pt), align: horizon + center,
  table.header([*Eloszlás*], [$g(z)$], [$EE X$], [$Var X$]),
  [$B(p)$ (indikátor)], [$q + p z$], [$p$], [$p q$],
  [$Bin(n,p)$], [$(q+p z)^n$], [$n p$], [$n p q$],
  [$Poi(lambda)$], [$e^(lambda(z-1))$], [$lambda$], [$lambda$],
  [$Geo(p)$, $X in {1,2,...}$], [$ds((p z)/(1 - q z))$], [$ds(1/p)$], [$ds(q/p^2)$],
  [$Geo(p)$, $X in {0,1,...}$], [$ds(p/(1-q z))$], [$ds(q/p)$], [$ds(q/p^2)$],
  [kocka], [$ds((z+z^2+dots+z^6)/6)$], [$ds(7/2)$], [$ds(35/12)$],
)
#tip[$q = 1-p$. Pl.: 10 kocka összege: $g_Y = g_X^(10)$; „6-osig dobunk”: $Z ~ Geo(1\/6)$ az $\{1,2,...\}$-n.]

*Poisson ritkítása:* $N ~ Poi(lambda)$, minden tagot $p$ val.-gel tartunk meg $==>$ $Poi(p lambda)$
(mert $e^(lambda(q+p z-1)) = e^(p lambda (z-1))$).

= 2. Galton–Watson elágazó folyamat

$Z_0 = 1$, $Z_(n+1) = sum_(i=1)^(Z_n) X_i$, ahol $X ~$ utódszám-eloszlás, $g = g_X$, $m = EE X$.
#box1[
$ g_(Z_n) = underbrace(g compose g compose dots compose g, n "-szer"), wide EE Z_n = m^n $
$ r_n := PP(Z_n = 0) = g(r_(n-1)), quad r_0 = 0 $
]
- *Kihalás:* $q = PP("kihal")$ a $g(s) = s$ legkisebb gyöke $[0,1]$-ben.
  $m <= 1$ ($X equiv.not 1$) $==>$ $q = 1$; $quad m > 1 ==> q < 1$ (iterációval: $s_(k+1) = g(s_k)$).
- *Össz-populáció* a kihalásig ($m<1$): $EE N = sum_n m^n = 1\/(1-m)$.
- *Pontosan $n$ generáció után hal ki:* $PP(Z_(n-1)!=0, Z_n = 0) = r_n - r_(n-1)$.
- $Z_0 = k$ esetén: $g_(Z_n)^k$, kihalás $q^k$, $EE Z_n = k m^n$.

= 3. Exponenciális eloszlás, Poisson-folyamat

#box1[
$ T ~ Exp(lambda): quad PP(T > t) = e^(-lambda t), quad EE T = 1/lambda quad "(örökifjú)" $
$ min(T_1,...,T_k) ~ Exp(lambda_1 + dots + lambda_k) $
$ PP(T_i "a legkisebb") = lambda_i / (lambda_1 + dots + lambda_k) $
]
*Poisson-folyamat* ($lambda$ intenzitás): $N(t) ~ Poi(lambda t)$; diszjunkt intervallumok számlálói függetlenek; ugrásközök $Exp(lambda)$.
- *Ritkítás/szétválogatás:* típusonként $p_i$ val. $==>$ független Poisson-folyamatok $p_i lambda$ intenzitással.
- *Összefésülés:* független PF-ek összege PF $lambda_1+lambda_2$ intenzitással.
#box1[*Feltételes:* $N(t) = n$ mellett a pontok függetlenek, egyenletesek $[0,t]$-n:
$ PP(N(s) = k | N(t) = n) = binom(n,k) (s/t)^k (1-s/t)^(n-k) $]
- *Későbbi rész a korábbitól független:* $PP(N(10)=4 | N(5)=3) = PP(N_([5,10]) = 1)$.

= 4. Diszkrét idejű Markov-lánc

$P_(i j) = PP(X_(n+1) = j | X_n = i)$, sorösszegek $= 1$.
#box1[
$ PP(X_n = j | X_0 = i) = (P^n)_(i j) $
$ PP(i_0 -> i_1 -> dots -> i_n) = P_(i_0 i_1) P_(i_1 i_2) dots P_(i_(n-1) i_n) $
$ "Stacionárius:" quad pi P = pi, quad sum_i pi_i = 1 quad (<=> (P^T - I) pi^T = 0) $
]
Kis $n$-re: a lehetséges trajektóriák valószínűségeit összeadjuk.

*Alaptétel:* véges, irreducibilis $==>$ egyetlen $pi$, és
- *ergodtétel:* az $i$-ben töltött lépések hányada $-> pi_i$; $f$ időátlaga $-> sum_i pi_i f(i)$;
  az $i -> j$ átmenetek hányada $-> pi_i P_(i j)$ (pl. „hányadik akadályon bukik el”: $pi_i P_(i,"bukás") \/ sum_k pi_k P_(k,"bukás")$);
- *aperiodikus* is $==> PP(X_n = j) -> pi_j$ (nagy $n$-re $approx pi_j$).
- *periodikus, $d = 2$:* rossz paritású lépésszámra $PP(X_n = j) = 0$, jó paritásúra $PP(X_n=j) approx 2 pi_j$.

#tip[Aperiodikus, ha pl. van hurok ($P_(i i)>0$) vagy egy állapotba 2 és 3 lépésben is vissza lehet térni. Páros kör / kétosztályú gráf $==>$ $d=2$.]

*Gyors $pi$-k:*
- *Születési–halálozási lánc* (csak $plus.minus 1$ lépés): $pi_i P_(i,i+1) = pi_(i+1) P_(i+1,i)$.
- *Bisztochasztikus* $P$ (oszlopösszegek is 1) $==>$ $pi$ egyenletes.
- *Véletlen bolyongás gráfon* (szomszédot egyenletesen): $pi_i = op("deg")(i) \/ sum_k op("deg")(k)$.

= 5. Folytonos idejű Markov-lánc

$lambda_(i j)$: $i -> j$ ugrási ráta; $lambda_i = sum_(j != i) lambda_(i j)$: elugrási ráta.
#box1[
$ G_(i j) = lambda_(i j) quad (i != j), wide G_(i i) = -lambda_i quad ("sorösszeg" = 0) $
$ "tartózkodási idő" ~ Exp(lambda_i), quad "beágyazott lánc: " Q_(i j) = lambda_(i j) / lambda_i $
$ P(t) = e^(t G) $
$ "rövid " Delta t: quad PP(X(Delta t) = j | X(0) = i) approx lambda_(i j) Delta t quad (j != i) $
$ PP("elugrik " i"-ből") approx lambda_i Delta t $
$ "Stacionárius:" quad pi G = 0, quad sum_i pi_i = 1 $
]
- Adott $lambda_i$ és $Q$: $lambda_(i j) = lambda_i Q_(i j)$. Pl. $Exp$ ideig vár, majd érmével dönt.
- *„Valamelyik” eseménye:* $k$ független $Exp(mu)$ óra közül az első ráta $k mu$ (pl. 2 égő körte, 2 fodrász).
- *Ergodtétel:* véges, irreducibilis $==>$ hosszú távon az idő $pi_i$ hányada $i$-ben; $f$ időátlaga $sum_i pi_i f(i)$; $PP(X(t) = j) -> pi_j$ (nincs periodicitás).
- Ha $tilde(pi)$ a beágyazott lánc stac. eloszlása: $pi_i prop tilde(pi)_i \/ lambda_i$.
- *Minden $lambda_i = lambda$:* az ugrások időpontjai $lambda$-intenzitású Poisson-folyamat.
- *Születési–halálozási:* $pi_i lambda_(i,i+1) = pi_(i+1) lambda_(i+1,i)$.
#box1[
*M/M/1 sor* (érkezés $lambda$, kiszolgálás $mu$, $rho = lambda\/mu < 1$):
$ pi_i = (1-rho) rho^i, wide "átlagos sorhossz" = rho/(1-rho) $
Hasznos: $sum_(i>=0) q^i = ds(1/(1-q))$; $pi_i = p q^i$ esetén $sum i pi_i = ds(q/p)$.
]

#place(bottom + center, scope: "parent", float: true, clearance: 8pt, block(width: 100%)[
  #block(width: 100%, fill: accent, inset: (x: 5pt, y: 3pt), radius: 2pt,
    align(left, text(fill: white, weight: "bold", size: 10pt)[9. Táblázatok (kvantilisek)]))
  #v(-0.35em)
  #grid(columns: 4, column-gutter: 1fr, align: top,
    stack(spacing: 3pt, text(size: 8.8pt, weight: "bold", fill: accent)[Student-$t$: $t_"df" (p)$], table(columns: 5, stroke: 0.4pt + rgb("#bbb"), inset: (x: 3.2pt, y: 2.4pt), align: center,
  table.cell(fill: soft)[*df*], table.cell(fill: soft)[*0.95*], table.cell(fill: soft)[*0.975*], table.cell(fill: soft)[*0.99*], table.cell(fill: soft)[*0.995*],
  [1], q[6.314], q[12.706], q[31.821], q[63.657],
  [2], q[2.920], q[4.303], q[6.965], q[9.925],
  [3], q[2.353], q[3.182], q[4.541], q[5.841],
  [4], q[2.132], q[2.776], q[3.747], q[4.604],
  [5], q[2.015], q[2.571], q[3.365], q[4.032],
  [6], q[1.943], q[2.447], q[3.143], q[3.707],
  [7], q[1.895], q[2.365], q[2.998], q[3.499],
)),
    stack(spacing: 3pt, text(size: 8.8pt, weight: "bold", fill: accent)[Student-$t$ (folyt.)], table(columns: 5, stroke: 0.4pt + rgb("#bbb"), inset: (x: 3.2pt, y: 2.4pt), align: center,
  table.cell(fill: soft)[*df*], table.cell(fill: soft)[*0.95*], table.cell(fill: soft)[*0.975*], table.cell(fill: soft)[*0.99*], table.cell(fill: soft)[*0.995*],
  [8], q[1.860], q[2.306], q[2.896], q[3.355],
  [9], q[1.833], q[2.262], q[2.821], q[3.250],
  [10], q[1.812], q[2.228], q[2.764], q[3.169],
  [12], q[1.782], q[2.179], q[2.681], q[3.055],
  [15], q[1.753], q[2.131], q[2.602], q[2.947],
  [20], q[1.725], q[2.086], q[2.528], q[2.845],
  [$infinity$], q[1.645], q[1.960], q[2.326], q[2.576],
)),
    stack(spacing: 3pt, text(size: 8.8pt, weight: "bold", fill: accent)[$chi^2_"df" (p)$], table(columns: 4, stroke: 0.4pt + rgb("#bbb"), inset: (x: 3.2pt, y: 2.4pt), align: center,
  table.cell(fill: soft)[*df*], table.cell(fill: soft)[*0.90*], table.cell(fill: soft)[*0.95*], table.cell(fill: soft)[*0.99*],
  [1], q[2.706], q[3.841], q[6.635],
  [2], q[4.605], q[5.991], q[9.210],
  [3], q[6.251], q[7.815], q[11.345],
  [4], q[7.779], q[9.488], q[13.277],
  [5], q[9.236], q[11.070], q[15.086],
  [6], q[10.645], q[12.592], q[16.812],
  [7], q[12.017], q[14.067], q[18.475],
  [8], q[13.362], q[15.507], q[20.090],
)),
    stack(spacing: 3pt, text(size: 8.8pt, weight: "bold", fill: accent)[Normális], table(columns: 2, stroke: 0.4pt + rgb("#bbb"), inset: (x: 3.2pt, y: 2.4pt), align: center,
  table.cell(fill: soft)[*$p$*], table.cell(fill: soft)[*$Phi^(-1)(p)$*],
  [0.90], q[1.282], [0.95], q[1.645], [0.975], q[1.960], [0.99], q[2.326], [0.995], q[2.576],
)),
  )
])

= 6. Határeloszlás-tételek, nagy eltérések

$S_n = X_1 + dots + X_n$ független, $m = EE X_i$, $sigma^2 = Var X_i$.

#box1[
*CHT:* $PP(ds((S_n - n m)/(sigma sqrt(n))) < x) approx Phi(x)$ \
*Berry–Esseen* (a CHT közelítés hibája):
$ sup_x abs(PP((S_n - n m)/(sigma sqrt(n)) < x) - Phi(x)) <= (C dot EE abs(X - m)^3)/(sigma^3 sqrt(n)) $
]

#box1[
*Hoeffding* ($a_i <= X_i <= b_i$ korlátos), $t > 0$:
$ PP(S_n >= EE S_n + t) <= exp(-(2 t^2)/(sum_(i=1)^n (b_i - a_i)^2)) $
Alsó farokra ugyanez: $PP(S_n <= EE S_n - t)$. A $X_i$-k nem kell, hogy azonos eloszlásúak legyenek.
]

#box1[
*Cramér* (azonos eloszlás):
$ a > m: quad PP(S_n \/ n >= a) lt.tilde e^(-n I(a)) $
$ b < m: quad PP(S_n \/ n <= b) lt.tilde e^(-n I(b)) $
$ I(x) = sup_t (t x - ln EE e^(t X)) $
]
#table(columns: (auto, 1fr), stroke: 0.4pt + rgb("#bbb"), inset: 3.2pt, align: (left, center),
  table.header([*Eloszlás*], [*Rátafüggvény $I(x)$*]),
  [$B(p)$], [$ds(x ln x/p + (1-x) ln (1-x)/(1-p))$],
  [$Geo(p)$ $\{1,2,...\}$], [$ds((x-1) ln (x-1)/(1-p) - x ln x - ln p)$],
  [$Poi(lambda)$], [$ds(x ln x/lambda - x + lambda)$],
  [$Exp(lambda)$], [$lambda x - 1 - ln(lambda x)$],
  [$N(m, sigma^2)$], [$(x-m)^2 \/ (2 sigma^2)$],
)
#tip[Korlátos $X_i$ $->$ Hoeffding; ismert, azonos eloszlás $->$ Cramér (élesebb).]

= 7. Maximum likelihood becslés

#box1[
$ L(theta) = product_(i=1)^n f_theta (x_i) quad "(diszkrét: " PP_theta (X = x_i)")" $
$ ell(theta) = ln L(theta) = sum_(i=1)^n ln f_theta (x_i) -> max, wide ell'(theta) = 0 $
]
#table(columns: (1fr, 2.9cm), stroke: 0.4pt + rgb("#bbb"), inset: (x: 3.8pt, y: 4.6pt), align: horizon + center,
  table.header([*Sűrűség / valószínűség*], [*$hat(theta)_"ML"$*]),
  [$c(x) dot theta e^(-theta h(x))$ \ #text(size: 8.5pt)[pl. $2 theta x e^(-theta x^2)$, $3 alpha x^2 e^(-alpha x^3)$, $ds(theta/x^2) e^(-theta\/x)$]], [$ds(n/(sum h(x_i)))$],
  [$theta^k c(x) e^(-theta x)$ \ #text(size: 8.5pt)[pl. $ds(theta^3 x^2 / 2) e^(-theta x)$, itt $k=3$]], [$ds((k n)/(sum x_i))$],
)
#v(-0.62em)
#table(columns: (1fr, 2.9cm), stroke: 0.4pt + rgb("#bbb"), inset: (x: 3.8pt, y: 4.6pt), align: horizon + center,
  [$alpha x^(alpha - 1)$, $quad x in (0,1)$], [$ds(-n/(sum ln x_i))$],
  [$alpha (1-x)^(alpha - 1)$, $quad x in (0,1)$], [$ds(-n/(sum ln(1-x_i)))$],
  [$(k+1)(1-theta)^k theta^2$], [$ds((2n)/(2n + sum k_i))$],
  [$N(m, sigma^2)$, $m$ ismert: $hat(sigma)^2$], [$ds(1/n) sum (x_i - m)^2$],
)
#tip[A vizsgán a „nagy eltérés becslés a paraméterre” is ML-becslést jelent (a megoldások szerint).]

= 8. Hipotézisvizsgálat

Szint: $1 - epsilon$ (pl. 95% $->$ $epsilon = 0.05$). $K$: kritikus érték. Döntés: $H_0$-t *elutasítjuk*, ha a statisztika a kritikus tartományba esik.

#box1[
$ overline(x) = 1/n sum x_i, quad S_n^2 = 1/n sum x_i^2 - overline(x)^2, quad S_n^(*2) = n/(n-1) S_n^2 $
]

== Várható értékre (normális minta)
#box1[
#grid(columns: (auto, 1fr), row-gutter: 7pt, column-gutter: 4pt, align: (left + horizon, center + horizon),
  [*Egymintás $u$* \ #text(size: 8.5pt)[$sigma$ ismert]], $u = ds((overline(x) - mu)/sigma) sqrt(n)$,
  [*Egymintás $t$* \ #text(size: 8.5pt)[$sigma$ ismeretlen]], $t = ds((overline(x) - mu)/(S_n^*)) sqrt(n), quad "df" = n - 1$,
  [*Kétmintás $u$* \ #text(size: 8.5pt)[$sigma_1, sigma_2$ ismert]], $u = ds((overline(x) - overline(y))/sqrt(sigma_1^2 \/ n_1 + sigma_2^2 \/ n_2))$,
)
*Kétmintás $t$* ($sigma_1 = sigma_2$, ismeretlen), $"df" = n_1 + n_2 - 2$:
$ t = (overline(x) - overline(y))/sqrt((n_1 - 1) S_1^(*2) + (n_2 - 1) S_2^(*2)) sqrt((n_1 n_2 (n_1 + n_2 - 2))/(n_1 + n_2)) $
]
#table(columns: (auto, 1fr, 1fr), stroke: 0.4pt + rgb("#bbb"), inset: 3.5pt, align: (left, center, center),
  table.header([*$H_0$*], [*$u$-próba: elutasít, ha*], [*$t$-próba: elutasít, ha*]),
  [$m = mu$], [$abs(u) > Phi^(-1)(1 - epsilon\/2)$], [$abs(t) > t_(n-1)(1 - epsilon\/2)$],
  [$m <= mu$], [$u > Phi^(-1)(1-epsilon)$], [$t > t_(n-1)(1-epsilon)$],
  [$m >= mu$], [$u < -Phi^(-1)(1-epsilon)$], [$t < -t_(n-1)(1-epsilon)$],
)
#tip[Egyoldali $H_0$: ha $overline(x)$ már a $H_0$ oldalán van (pl. $H_0: m <= 10$ és $overline(x) = 9.99$), számolás nélkül elfogadjuk.]

== $chi^2$-próbák ($K = chi^2_"df" (1 - epsilon)$, elutasít, ha $chi^2 > K$)
#box1[
*Illeszkedés* ($r$ kategória, $nu_i$ darab, $p_i$ hipotetikus):
$ chi^2 = sum_(i=1)^r (nu_i - n p_i)^2/(n p_i), quad "df" = r - 1 - s $
($s$ = becsült paraméterek száma, általában 0)
]
*Arányra* (pl. 100-ból 60 lány, $H_0: p = 0.7$): illeszkedésvizsgálat két kategóriával, vagy
$ u = (hat(p) - p_0)/sqrt(p_0 (1-p_0) \/ n) quad (chi^2 = u^2, "ugyanaz a döntés") $
#box1[
*Homogenitás* (két minta, $n = sum nu_i$, $m = sum mu_i$):
$ chi^2 = n m sum_(i=1)^r ((nu_i \/ n - mu_i \/ m)^2)/(nu_i + mu_i), wide "df" = r - 1 $
]
#box1[
*Függetlenség* ($r times s$ tábla, $nu_(i j)$, peremek $nu_(i dot)$, $nu_(dot j)$):
$ chi^2 = sum_(i,j) (nu_(i j) - nu_(i dot) nu_(dot j) \/ n)^2/(nu_(i dot) nu_(dot j) \/ n), quad "df" = (r-1)(s-1) $
2×2-es táblán ez és a homogenitásvizsgálat ugyanazt adja.
]

