# Remote particles at every order

Proposed proof for [Physics Commons question 3443](https://github.com/OpenRSI-Foundation/physics-commons/issues/3443). Internal research draft begun 19 December 2026, 09:52 UTC. External review pending.

In the unit disk let $X(t,x)$ be the bounded-vorticity Euler flow with initial curl $f$ and impermeable wall. Write $P_n(f;x)=\partial_t^n X(0,x)/n!$, $L_n=1+\lceil\log_2 n\rceil$, and $E=\{1/2\le|x|\le3/4\}$. The norm in the question is
$$
       \|f\|_{*}=\|f\|_\infty+
         \sup_{x\ne y}(1+\log(2/|x-y|))|f(x)-f(y)|.
$$

**Claim.** The answer is affirmative. There is a single real continuous vorticity supported in the central quarter disk, of integral zero and with the prescribed inverse-log norm at most one, for which
$$
        |P_n(f;x)|\ge (c\log n)^n
        \qquad(n\ge n_0,\quad 1/2\le |x|\le 3/4).
$$

The [proposers' note](https://github.com/DelicateNorman/euler-remote-annulus/tree/d74eff27aff178587a6ac6ffbe006be406a120b2) supplies two important ideas. Two small probes suffice for a distant quadrupole signal, and their mutual monopole cancels by antisymmetry. For a single order one needs to prevent zeros that can move across a two-dimensional set. We use a particular sequence of annuli where the first complex degeneracy of the strain is asymmetric. At either of the two closest imaginary times only one of the two Cauchy projections degenerates. Both use the same real direction. The annuli omit that direction altogether, while each pair of small probes has exactly that separation direction. The conjugate poles give a coherent, nonzero signal. Different annular sizes contribute with the same phase.

The calculations are first made for smooth, finitely truncated data. We use the continuous-data jet and approximation theorem recorded under “Input estimates on the disk” in [the source note](https://github.com/DelicateNorman/euler-remote-annulus/blob/d74eff27aff178587a6ac6ffbe006be406a120b2/submission/proof.md), with its [linked proof](https://github.com/DelicateNorman/euler-every-order/blob/2c5261018e19a2938a0ff54c327031ea18e2f0c5/proof.pdf). Only convergence for each fixed order and homogeneity under multiplication of the data by a scalar are used. The appendix includes the argument.

## 1. Coordinates and the limiting strain

For a real point write $z=x_1+ix_2$, $w=\bar z$. Use independent coordinates $Z,W$ after complexifying time. The plus component of the disk velocity kernel is
$$
 K^+(X,Y)=\frac{i}{2\pi}
       \left(\frac1{W_X-W_Y}+\frac{Z_Y}{1-W_X Z_Y}\right),
 \tag{1}
$$
and the minus component interchanges the letters and negates the prefactor. This follows by differentiating the Dirichlet Green function. The trajectory equation is obtained by integrating against the initial curl in labels with ordinary area measure. For smooth data this identity at real time follows from transport and preservation of area. Analytic solutions of the label equation near zero therefore compute the Taylor coefficients. For example uniqueness near zero among the real smooth motions follows from the local estimates in Section 3.

Let $g(\theta)$ be smooth with period $\pi$, invariant under $\theta\mapsto\pi/2-\theta$. Given a complex two-by-two matrix $M$ near the identity write
$$
 \begin{aligned} S_{12}(M)&=-\frac i4\int_0^{2\pi}
       \frac{g(\theta)\,d\theta}
       {(M_{21}e^{i\theta}+M_{22}e^{-i\theta})^2},
 \\
 S_{21}(M)&=\frac i4\int_0^{2\pi}
       \frac{g(\theta)\,d\theta}
       {(M_{11}e^{i\theta}+M_{12}e^{-i\theta})^2},
 \qquad S_{11}=S_{22}=0.\end{aligned}
$$
We will fix such a $g$ so that the solution
$$
      M'=G M,\quad (uG)'=S(M),\quad M(0)=I, \qquad
      G(u)=\int_0^1 S(M(vu))\,dv                                  \tag{2}
$$
has the properties below. Both $M$ and $G$ are analytic on a neighborhood of the closed circle and its interior $|u|\le T$ for some $T>0$. Here and below a modulus bound on a complex variable denotes the full disk. Put
$$
  p=M_{12}/M_{11},\qquad q=M_{21}/M_{22}.
$$
The diagonal entries are nonzero and $\det M=1$. We require
$$
 |p(u)|,|q(u)|\le1,\qquad p(iT)=i,\qquad q(-iT)=-i,              \tag{3}
$$
with no other equalities in the respective rows. The contacts are strictly increasing in the radial variable and strictly quadratic maxima in the angular variable. The projections $M(u)(e^{i\theta},e^{-i\theta})$ have both components bounded away from zero on the support of $g$, uniformly on a slightly larger disk. In particular the direction
$$
               e=e^{-i\pi/4}
$$
and its opposite have open neighborhoods disjoint from the support.

### Construction of the angular function

Start from $g_0=1+\operatorname{sgn}(\sin 2\theta)$. Where the row ratios are less than one, the constant part contributes zero and
$$
  S_{12}=\frac1{M_{22}^2-M_{21}^2},\qquad
  S_{21}=\frac1{M_{11}^2-M_{12}^2}.
$$
For example expand $(1+q e^{2i\theta})^{-2}$ and use the sine coefficients of the square wave. These expressions give analytic continuations. Equation (2) gives $G_{12}=G_{21}=1$, $M_{11}=M_{22}=\cosh u$, $M_{12}=M_{21}=\sinh u$. The first contacts of the two ratios are simultaneous at $\pm i\pi/4$. Their nondegeneracy follows directly from $|\tanh u|^2=(\cosh(2\Re u)-\cos(2\Im u))/(\cosh(2\Re u)+\cos(2\Im u))$.

For the splitting calculation subtract mass $\varepsilon$ from $g_0\,d\theta$ at each of the four axes. These point contributions are analytic on a neighborhood of the above matrix path. Solutions of (2) depend analytically on this parameter on a fixed slightly larger disk. Indeed use the last integral in (2), Picard iteration near zero, and continue along radial segments using the integral equation and Gronwall's inequality. On $u=ir$ write
$$
 M=\begin{pmatrix}a&ib\\ic&d\end{pmatrix},\qquad
 G=\begin{pmatrix}0&\gamma\\\eta&0\end{pmatrix}.
$$
The six letters are real by the reflection symmetry of $g$. We have
$$
 a'=-\gamma c,\ b'=\gamma d,\ c'=\eta a,\ d'=-\eta b
$$
with derivatives in $r$. At zero perturbation $a=d=\cos r$ and $b=c=\sin r$. The perturbation at fixed matrix in $(r\gamma)'$ is $\varepsilon\kappa(r)$ along that path, with
$$
            \kappa(r)=2\sin r\cos r,
$$
and the perturbation in $(r\eta)'$ is its negative. This follows by substituting the axial directions in the two integrals. At first order set
$$
 D=\partial_\varepsilon\gamma=-\partial_\varepsilon\eta,\quad
 Y=\partial_\varepsilon(a^2+b^2)=-\partial_\varepsilon(c^2+d^2),\quad
 h=\partial_\varepsilon(bd-ac).
$$
The indicated antisymmetries also follow by interchanging $a,d$ and $b,c$ in the linearized equations. They give
$$
     Y'=2h,\qquad h'=2(D-Y),\qquad (rD)'=Y+\kappa.
$$
All three start at zero. Thus $Y=2\int_0^r\sin(2(r-s))D(s)\,ds$, and $D>0$ for $0<r\le\pi/4$ by the positive Volterra iteration. Since $ad+bc=1$,
$$
 \partial_\varepsilon \arctan(b/a)=h/2
               =\int_0^r \cos(2(r-s))D(s)\,ds>0
 \quad\text{at }r=\pi/4.
$$
The other row angle has the opposite change. Fix a sufficiently small positive $\varepsilon$. Smooth both the steps and the point masses, symmetrically, only in small neighborhoods of the axes. Their contributions converge together with all fixed derivatives on the compact matrix neighborhood used in the calculation, as is seen by integrating the differences there. The analytic continuations agree with the original integrals wherever the row ratios are less than one. The nondegenerate maxima remain on the imaginary axis by reflection symmetry. Real-time conjugation interchanges the rows. Consequently the first contacts obey (3). Their sole real null direction up to sign is $e$. The smooth profile vanishes near that direction. The actual integrals in $S$ now have their denominators bounded below on the support through, and slightly beyond, these contacts. This proves all the stated properties. The same projection bound holds on small fixed neighborhoods of the directions $\pm i e$.

## 2. Layers and time scales

Fix a real smooth radial function $h$ supported in $1<r<2$ with
$$
                \int h(r)\,dr/r=\pi/2,\qquad \int h(r)r\,dr=0.
$$
Two disjoint radial bumps suffice. Use the profile $h(r)g(\theta)$ with ordinary area measure in the normalized plane. The first condition makes its contribution to the planar velocity gradient at zero under an affine deformation equal to $S(M)$. The second makes its total mass zero.

Choose a small fixed $b_0>0$ and set $c_0=b_0 i e$. Choose $L$ large and finally a large fixed starting index $J$. All constants in the estimates below may depend on the chosen angular function, $b_0$ and the fixed smooth reference profiles. Bounds specified as uniform in $L$ hold once $L$ is sufficiently large. At layer $j\ge J$ put
$$
 R_j=e^{-Lj},\qquad d_j=j^{-3},\qquad r_j=j^{-8},\qquad
 p_j=j^{-300},\qquad H_m=\sum_{j=J}^m j^{-1}.
$$
Here $p_j$ denotes a mass and is distinct from the ratio $p(u)$ in (3). Work in normalized spatial coordinates obtained by dividing by $R_j$. The main vorticity is $j^{-1}h(r)g(\theta)$. Add a radial smooth packet of integral $p_j$ and radius $r_j$ at each of
$$
        c_0+d_j e/2,\quad c_0-d_j e/2,\quad
       -c_0-d_j e/2,\quad -c_0+d_j e/2.                      \tag{4}
$$
Take a fixed nonnegative smooth unit-integral reference bump in the open unit disk. Subtract $4p_j$ times a fixed smooth unit-integral density supported in the main annulus away from the omitted directions and invariant under both symmetries. Call these four packets and their mass correction the probe term. The resulting layer has zero mass and is centrally even and invariant under $x_1\leftrightarrow x_2$. The physical mass is the normalized mass times $R_j^2$.

Let $f^{[m]}$ denote the sum through $m$ and $f$ its uniform limit. The support is in the central quarter disk and the integral is zero. On each normalized layer the sup norm and the first derivative are at most $C/j$, including the very small packets. For a physical increment $a$ the difference on the $j$th layer is bounded by $(C/j)\min(1,|a|/R_j)$ and only two layers can be involved. Thus the norm of the question is finite, and multiplying by a single positive constant at the end will enforce its unit bound.

We compare consecutive truncations in the time variable
$$
            u=H_m t,\qquad b_j=1/(jH_m)\quad (J\le j\le m).
$$
For this comparison multiply the full $m$th layer by $\theta\in[0,1]$. Multiply the probe terms in all layers $m/2<j\le m$ by a common parameter $\lambda$. These are called the recent probes. The layer and data symmetries persist. We will work on a disk $|u|\le\sigma_m$, with $\sigma_m\to T$, up to which there is a projection gap of order $b_m$ in the last layer. The disk is the same for both truncations. The next sections establish the quantitative estimates needed there.


## 3. Two estimates for a Cauchy integral in labels

We give details because a small-time bound with an unspecified exponential constant would lose the required coherence.

Use an ordinary bounded ball or smooth annulus in the label plane, with smooth density $a$ compactly supported in its interior. One component of a local velocity, apart from a fixed constant, is
$$
       C_Ya(x)=\int \frac{a(y)\,dy}{Y(x)-Y(y)}.
$$
Here $Y$ is one complex coordinate of the motion, hence a map of the real label plane into $\mathbb C$. Write $Y(x)=A x+v(x)$, where the real-linear map $A$ has upper singular value uniformly bounded above and below and lower singular value at least $\delta$, $0<\delta\le1$. Translation is immaterial. Below all fields may also be evaluated on smaller closed subdomains containing the supports, using one fixed extension to a slightly larger ball. Constants depend on those fixed domains. We use $s=6$ as a low Sobolev order.

**Crude estimate.** If $\|v\|_{H^s}\le c\delta$ with a sufficiently small fixed $c$, then
$$
 \|C_Y a\|_{H^s}\le C\delta^{-1}\|a\|_{H^{s-1}},\qquad
 \|D^k C_Y[a]\|\le C_k\delta^{-k-1}\|a\|_{H^{s-1}} .             \tag{5}
$$
The derivatives are with respect to $Y$ in the same space. These maps are complex analytic. To see this, extend $v$ with compact support and a bounded extension operator. The extended $Y$ is a real diffeomorphism of fixed orientation. The first-order operator
$$
      L_Y=Y_{x_2}\partial_1-Y_{x_1}\partial_2
$$
applied to the integral gives a fixed constant times $a$, by the fundamental solution of the Cauchy equation and change of variables. The sign of the constant depends on the orientation. The symbol of $L_A$ has modulus at least $\delta|\xi|$. The Fourier estimate for $\nabla C_Ya$ in $H^{s-1}$ therefore absorbs the perturbation, by the algebra property of $H^{s-1}$. For example the local extension may be a single smooth-domain extension bounded in each of the finitely many Sobolev orders used. One may first work with smooth diffeomorphisms, where the derivative of the integral is square integrable at infinity, then approximate. The undifferentiated integral on the domain has the asserted bound by absolute integration. Analyticity follows either by inverting the first-order equation for the gradient by a Neumann series and fixing its constant by integration, or by the pointwise convergent geometric series and the locally bounded Sobolev norm. Cauchy's inequalities on a slightly smaller ball give the derivative bounds.

**Smooth estimate.** For each fixed number of spatial and data derivatives and each fixed output order, (5) can be replaced by a bound independent of $\delta$ on smooth inputs, at a cost of finitely many input derivatives. Require $v$ small in $C^2$ and small compared with $\delta$ in $C^1$. The bound is linear in the higher norm of $a$, multilinear in the norms of the variation directions, and locally bounded in the higher norms of $Y$. To verify it, extend the inputs as above and write $y=x+r(\cos\phi,\sin\phi)$. The area factor cancels the radial denominator. The remaining denominator is
$$
 D(\phi)=\big(Y(x+r(\cos\phi,\sin\phi))-Y(x)\big)/r .
$$
It is smoothly defined at $r=0$. Differentiation leaves angular integrals of smooth numerators divided by fixed positive powers of $D$. Where $|D|$ can be small, $|D'|$ is bounded below, since the upper singular value is bounded below and the perturbation is small in $C^1$. Use a bounded smooth partition, and integrate by parts with $(D^{1-k})'=(1-k)D' D^{-k}$ to reduce to $k=1$. After a phase rotation the real part is a valid coordinate $v_0$ on each crossing interval, with the crossing in its interior. The imaginary part $b(v_0)$ satisfies $b(0)\ne0$. Subtracting the numerator at zero leaves a bounded integrand. Replacing $b(v_0)$ by $b(0)+v_0 b'(0)$ in the remaining term has bounded error by Taylor's formula, since both denominators have modulus at least $|v_0|$. The integral of the reciprocal of the affine expression over a fixed symmetric interval is bounded independently of $b(0)$, by its logarithmic primitive. This proves the estimate after integration over the bounded $r$ range. Only a finite number of derivatives have been used.

Here are two useful consequences. On a radial time segment of bounded length let a normalized main trajectory solve
$$
       V'=B V + U(u,V) + b\,C_V a,                               \tag{6}
$$
where the last term denotes both local components with their constants, and $C_V$ uses the complementary coordinate as in (1). The coefficient of the local term can also be smaller than $b$. Let $A'=BA$ give its linear comparison motion. Suppose $B$ is bounded, $U$ is analytic in the spatial arguments on a fixed neighborhood of the trajectories with norm $O(b)$ there, and the projection gaps of $A$ have lower bound $\delta(u)$ satisfying
$$
              b\ll\delta,\qquad
              \int b\,\delta^{-2}|du|\le C.                    \tag{7}
$$
For the main term $a$ ranges over a bounded set in every finite smooth norm. Then $V-Ax=O(b)$ in $H^6$ by (5), the smooth estimate applied to the affine term, and Gronwall's inequality. This argument closes by continuation if the lower bound for $\delta/b$ is sufficiently large. In fact $V-Ax=O_k(b)$ in *every fixed* spatial order. Here is a way to avoid any smallness assumption depending on the high order. Form iterates starting from $Ax$, solving the linear part exactly and evaluating the other two terms at the previous iterate. For any fixed number of steps and any fixed output order, successive differences are $O_k(b^\ell)$ at step $\ell$, by the smooth estimate with finite loss and induction from smooth initial inputs. Their $C^1$ norms stay within the same small fraction of the gap, since the first correction is $O(b)$ and subsequent corrections are $O(b^2)$. For sufficiently small $b$ the constants of this assertion need only the first correction. The residual after $\ell$ steps is $O_k(b^{\ell+1})$ in fixed spatial order. To estimate the true solution in high order directly, use (5) with $s$ replaced by that order. The absorption condition at this higher order can be avoided as follows. In differentiating $L_Y C_Ya=\mathrm{const}\,a$, the top derivative of $C_Ya$ multiplies only the *undifferentiated* perturbation of the principal coefficients, which is small in sup norm independently of order. More explicitly, differentiate the equation $k-1$ times before applying the Fourier bound in $L^2$. All terms where at least one derivative hits the coefficients involve $\nabla C_Ya$ through order at most $k-2$, and at most one factor of the highest derivative of $Y$. This yields, on any fixed bounded $H^k$ neighborhood with the stated $C^1$ smallness, bounds polynomial in $\delta^{-1}$ for $C_Ya$ and its derivatives, by induction. For stability at the top derivative one needs the following sharper difference estimate.

Let $\widetilde V$ be a smooth iterate as above, $E=V-\widetilde V$, and $D=C_V a-C_{\widetilde V} a$. Then
$$
                 L_V D=-L_E C_{\widetilde V}a .
$$
Use a fixed extension of the perturbations $V-Ax$ and $\widetilde V-Ax$ vanishing outside a larger ball $B_*$. Then $E$ is extended by the same linear operator. The smooth estimate bounds the last factor in all fixed orders needed on $B_*$. In the next estimate write
$$
       N_k(D)=\|D\|_{L^2(B_*)}+
                     \|\nabla D\|_{H^{k-1}(\mathbb R^2)} .
$$
This norm controls $H^k$ on the original domain and retains the global gradient needed for the Fourier bound. Assuming a bounded $H^k$ norm of $V$, the same differentiation gives
$$
 N_k(D)\le C_k\delta^{-1}
       (\|E\|_{H^k}+N_{k-1}(D))+ C\delta^{-2}\|E\|_{H^6}
                                                                  \tag{8}
$$
for $k>6$, using the usual product inequality for the commutator (each summand contains a derivative of a principal coefficient and a derivative of $D$ of order at most $k-1$). The last term accounts for the undifferentiated integral. At order six use (5), whose proof gives the same estimate for $N_6$. Thus the residual estimate and Gronwall at low order give $E=O(b^{\ell+1})$ there. At each further order (8) loses at most a fixed additional power of $b^{-1}$ in the lower-order forcing, since $\delta\gtrsim b$, and its top-order coefficient is integrable by (7). Taking $\ell$ large proves $E=O_k(b^2)$ up to the desired order. The provisional bound on $V$ closes by continuation, starting from its smooth initial value. This argument applies also to smooth solutions constructed by approximation of the equation or by continuation in $H^k$, since the local equation is analytic at each diffeomorphism with positive gap.

We will also use linearized evolutions with smooth inhomogeneities and smooth initial conditions. The same reasoning applies to a linear local term $b\,D C_V[a]\,U_1$. For clarity, iterate this term, now keeping the true smooth $V$ fixed. Consecutive corrections again gain a power of $b$ in arbitrary prescribed spatial order by the smooth estimate. For the residual use (5) at low order and $L_V(D C_V[a]\,U_1)=-L_{U_1}C_Va$ in (8) at high order. This proves uniform smooth bounds by the same finite iteration. If the smooth forcing depends on $U_1$ only through bounded lower norms, with analytic dependence on the *spatial* label of evaluation, it can be frozen at its actual values after the low-order bounds have been proved. Time derivatives are then obtained by differentiating the equations and using the smooth estimate with finite spatial loss. These arguments apply in either time direction along the segment, including to inverses of homogeneous linear evolutions. More explicitly, a spatially smooth bounded multiplication term in the linearized equation may be retained in its linear propagator in all the iterations. An inhomogeneity obtained by evaluating a spatially analytic field on the given smooth trajectory is smooth in the label by composition, which is all that this argument requires.


## 4. Uniform complex-time disk and its weights

We detail the estimates for the finite systems. The large fixed constant $K_0$ below can be chosen independently of $L$. Put
$$
       k_{ij}=\min(1,(R_j/R_i)^4),\qquad R_0=1
$$
where index zero stands for the observing particle. We use constants independent of $m,\theta$, and of $x\in E$. In assertions about closed disks, analyticity holds on an open neighborhood, possibly depending on $m$.

### 4.1. Coordinates of the finite system

For each main component take labels in a fixed smooth neighborhood of the support, strictly inside the region with the projection bound following (3). The neighborhood may have several connected components. Include the mass correction in this component. Divide its motion by $R_j$. For each probe pair use the chart $c+d_j y$, $|y|\le 2$, $c=\pm c_0$, and represent its normalized motion by
$$
                C_j(u)+d_j V_j(u,y),\qquad V_j(u,0)=0.
$$
The center is the value at $y=0$. The other center has the opposite sign. These definitions make sense even for passive pairs of mass zero. For the local planar velocity in this chart the density before division by $H_m$ has $H^6$ norm bounded by
$$
           C p_j d_j^{-2}(d_j/r_j)^7\le C j^{-259}.             \tag{9}
$$
This follows by rescaling a unit mass packet to radius $r_j/d_j$ in two dimensions. Differences of velocities at $y$ and zero remove any constant term before division by $d_j$. For the others, all spatially analytic external fields have uniformly bounded differences of this type by the mean-value formula. The low norm on a layer is the sum of $H^6$ norms on the indicated fixed domains and the absolute center coordinates. Use the ordinary finite-dimensional norm at an observer.

For trajectories sufficiently close to the matrices in (2) on the appropriate scales, the following estimates hold.

* Distinct components on the same layer have a uniform gap in both projections, apart from the two packets within a single pair already treated as one component. Indeed the projected main labels are bounded below, $b_0$ is chosen small, and the opposite pair centers have a gap bounded below by a fixed multiple of $b_0$. Different layers have this separation on the scale of the larger radius once $L$ is large. All wall denominators in (1) stay uniformly separated from zero. The observer stays within $O(1/H_m)$ of its original position, by (1) and the small radii.
* The interaction from layer $j$ to layer $i\ne j$, in the normalized equation with independent variable $u$, is analytic in the spatial evaluation argument with norm at most $C b_j k_{ij}$. The same bounds hold for fixed derivatives with respect to the layer motions, preserving central symmetry. For a smaller source, expand the direct fractions in the source position. The constant term vanishes by zero mass and odd terms vanish by central symmetry. The first remaining power is two, giving $R_j^4/R_i^4$ after including physical area and velocity normalization. The wall term has the same bound. For a larger source the velocity at zero vanishes by symmetry. Its linear term has size $C b_j$, and all higher terms together are bounded by $C b_j(R_i/R_j)^2$ by oddness. The analytic estimates follow from the convergent geometric series with a fixed margin. On the same layer the separated interactions have size $C b_j$, including their fixed derivatives. For estimates using (9) these statements remain true for $|\lambda|\le m^{225}$, with the recent mass corrections still multiplied by the same parameter as their packets. In particular the zero mass identities hold for every parameter.
* Let $B_i$ be the planar linear velocity from strictly larger layers at zero, plus the wall linear contribution of **all** layers at zero, in the normalized time. Define $A_i'=B_i A_i$, $A_i(0)=I$. The remainder in each component equation after removing $B_i$ and its own planar Cauchy term is analytic in the spatial evaluation argument of size $C b_i$. Here one uses
$$
 \sum_{j<i} b_j e^{-2L(i-j)}+\sum_{j>i} b_j e^{-4L(j-i)}
                 \le C e^{-2L} b_i.
$$
For the wall expansion after its linear term, the same estimate with $C b_i$ follows from $\sum_j b_j R_j^2\le C/H_m$ and $iR_i^2\le C$. This also bounds the wall self evaluation. For the pair chart the affine comparison is $A_i c,A_i y$ for the center and relative motion. The local Cauchy operator there is the difference of two evaluations of the same operator in Section 3.

Absence of a source layer when $\theta=0$ simply leaves passive charts for that layer. No extension into an omitted set of directions is needed for any external evaluation.

### 4.2. The stopping circle

First use $\theta=1,\lambda=0$ as reference. Write $s_i=\sum_{J\le j<i}b_j$ and $s_m=1-b_m$. On disks continuing from zero where the affine gaps satisfy (7) with a large lower ratio, the local estimates yield
$$
 \text{motion in layer }i = A_i\,(\text{initial label})+O(b_i)
                                                               \tag{10}
$$
in the low chart norms. For the main component use (6). For pair charts, including complex $\lambda$ in the stated large disk when applicable, (9) and (5) suffice. In fact $j^{-259}|\lambda|/H_m$ for a recent pair is at most $C m^{-34}/H_m$. For an older pair its affine gap is bounded below by a constant when $j\le\sqrt m$ and by $c/H_m$ otherwise, as proved just below. Its local term and its low Lipschitz bound are $O(b_j)$ in either case. The center equation involves an additional harmless factor $d_j$ on its local term. Gronwall applied with the bounded linear part proves (10). The bootstrap uses a fixed large ratio of gap to $b_i$ for the main components. In the reference problem all recent pairs are passive.

The matrices satisfy, uniformly on these disks,
$$
        A_i(u)=M(s_i u)+o(1),\qquad
        A'_i(u)=s_i M'(s_i u)+o(1),                             \tag{11}
$$
and
$$
        A_{i+1}(u)-A_i(u)
                   =b_i\big(u M'(s_i u)+o(1)\big)
                        \quad(i\to\infty,\ m\to\infty).          \tag{12}
$$
The latter holds for $i<m$. To check these statements the exact planar increment of $B_i$ is the shear of layer $i$. By (10) it is
$$
   B_{i+1}-B_i
     = b_i\big(S(A_i)+O(b_i)+O(i^{-299})\big)
$$
in the reference problem. The common wall term is $O(H_m^{-1})$. Compare the discrete sum with $\int_0^{s_i} S(M(vu))\,dv=s_iG(s_i u)$, using the bounded Lipschitz constants on the separated projections. The maximum step is $O(1/H_m)$, the accumulated errors tend to zero, and Gronwall along radii gives (11). The difference quotient $(A_{i+1}-A_i)/b_i$ solves the differentiated linear equation with forcing $(B_{i+1}-B_i)A_i/b_i$. Its limit, with $s=s_i$ as parameter, is $\partial_s M(su)=uM'(su)$ by (2). This gives (12). The comparisons also hold through two additional fixed derivatives in $u$. Indeed the first time derivatives in (10) obey the same bound by the smooth estimate on the main motions and the crude estimates on older pairs. The derivative of the shear uses only these separated evaluations. Repeat the comparison after differentiation. More generally the main motions have uniform bounds in all prescribed finite spatial and time orders by Section 3. Older pair charts have uniform bounds in low spatial norm with any fixed number of time derivatives. For $j>\sqrt m$ each fixed derivative of the Cauchy integral costs only a fixed power of $H_m$ by (5), overwhelmed by (9), and for $j\le\sqrt m$ the gap is fixed. This gives the time derivative bounds by induction, starting with the spatial bounds. All assertions requiring finitely many high orders are for sufficiently large $m$. In deriving time bounds, the separated fields at each step use only the already obtained time derivatives of the other motions, so the induction is simultaneous over layers.

Define the radius $\sigma_m$ by the first contact of the reference matrix $A_m$ with
$$
       \left|\frac{(A_m)_{12}}{(A_m)_{11}}(i\sigma_m)\right|
                               =1-K_0 b_m .                     \tag{13}
$$
Then $\sigma_m\to T$. In particular, for $|u|\le\sigma_m$ we have lower bounds for the two affine gaps, defined as one minus the modulus of each row ratio, by a constant times
$$
     \delta_i(u)=\min\left(1,\ K_0 b_m+\sigma_m-|u|
                                   +\sum_{i\le j<m}b_j\right). \tag{14}
$$
Here and below the constant may be decreased, independently of $K_0$ once it is sufficiently large. To justify the continuation assertion, every reference trajectory respects central inversion. Reflection in $x_1=x_2$ combined with reversal of time is another symmetry by (1). In the complex coordinates the reflection acts by $(Z,W)\mapsto(iW,-iZ)$. Together with reality at real time, this gives real diagonal and imaginary off-diagonal entries of $A_i$ on the imaginary axis and symmetry of each ratio modulus about that axis. Near the two contacts of (3), (11) in two derivatives implies the angular maximum remains exactly on the imaginary axis, with uniform strict radial growth there. For $s_i$ sufficiently close to one, (12) gives a positive increment at least $c b_i$ of the relevant ratio modulus near the corresponding contact, by strict radial growth of the limiting ratio. Away from these neighborhoods, or when $s_i$ is bounded away from one, there is a fixed positive margin by compactness. These facts give (14), including before the stopping circle with the current radius in place of $\sigma_m$ and the current gap at the last matrix in place of $K_0 b_m$.

For precision about this bootstrap, start on a fixed smaller disk. Continue while the last gap has not reached the stopping value, with the above gap and proximity estimates provisionally weakened by fixed factors. On a radial segment the integrals of $\max_i b_i\delta_i^{-2}$ are bounded uniformly. For $i\le\sqrt m$ use the fixed gap. For $\sqrt m<i\le m/2$ use the lower bound $c/H_m$ and $b_i\le1/(\sqrt m H_m)$. For $i>m/2$ use $b_i\le2b_m$ and the radial part in (14), which gives a bound $C/K_0$. Also $\min_i\delta_i/b_i$ can be made arbitrarily large by first increasing $K_0$, then $m$. Thus (10) and the fixed-order bounds above apply with room to spare. They give (11), (12) and strict improvements of the weakened estimates by the contact argument. The analytic ODE can continue whenever the gaps remain positive and the chart bounds hold. If the contact had not occurred by a fixed radius slightly above $T$, (11) and the strict limiting radial growth would contradict the positive gap. This proves the existence of the stopping circle. Constants in this argument are uniform for large $L$.

### 4.3. Variations and weighted stability

On this same disk the equations are solvable for $0\le\theta\le1$ and $|\lambda|\le m^{225}$. The estimates for the low norms remain valid there. The change of a recent probe term from zero to the allowed value has low-norm size $O(m^{-34}/H_m)$ per layer before the Cauchy factor. Even with the maximal reciprocal gap and summing over all recent layers this is $o(b_m)$. Its effects through the main components are smaller. Changing $\theta$ changes the main local equation of layer $m$ by a source $O(b_m)$ by the smooth estimate for that component. It changes an earlier normalized field by a source of size $O(b_m k_{im})$. The resulting variation satisfies
$$
        \|\partial_\theta X_i\|_{\mathrm{chart}}
                      \le C b_m k_{im},\qquad
        |\partial_\theta X_0|\le C b_m R_m^4 .                 \tag{15}
$$
Here $X_i$ denotes all normalized motions on layer $i$, and $X_0$ is the physical observer. For the first assertion about changes in the recent terms one can interpolate the complex parameter on a line segment. For (15) divide by the indicated weights in the differentiated equations and use
$$
                         k_{ij}k_{j\ell}\le k_{i\ell}.
$$
The off-diagonal interactions then have bounded row sums by $\sum b_j=1$. The diagonal terms are integrable uniformly by (5), (14) and the integral just proved. Gronwall proves the estimates. The affine matrices vary by at most $C b_m$ as well. These arguments close by continuation in the parameters, choosing $K_0$ larger than fixed multiples of the bounds for these changes. In using the smooth estimate at the main components under variation, the high spatial bounds in Section 3 require only the analytic spatial norm of the separated exterior fields, which is controlled by the low norms. Holomorphic dependence on $\lambda$ follows from the analytic equations. For $\lambda=0$ all the fixed smooth bounds in the preceding subsection, including those for the passive recent charts, hold uniformly in $\theta$. The high time derivative bounds on the old active probes use only their low chart norms with time derivatives.

We record explicitly the analogous rule for linearized evolutions at $\lambda=0$, restricted to **centrally odd** source displacements. Define the central-oddness involution $(\mathcal I U)_i(y)=-U_i(-y)$ on every active layer $i$ (meaning $U_i(-y)=-U_i(y)$ on the main component, and opposite displacements $U_{i,-}(-y)=-U_{i,+}(y)$ across the two opposite pair charts at $\pm c_0$, i.e. $\delta C_{i,-}=-\delta C_{i,+}$ and $\delta V_{i,-}(-\eta)=-\delta V_{i,+}(\eta)$); the massless observer component $X_0$ exerts no force on any layer and is left unconstrained. Call an active displacement $U$ centrally odd if $\mathcal I U=U$ on all active layers.

This restriction is necessary for the fourth-power scaling. For a smaller source layer $j>i$ (or $i=0$, $R_0=1$) with centrally even vorticity density $\tilde f_j(-y)=\tilde f_j(y)$ and centrally odd background motion $Y_{0,j}(-y)=-Y_{0,j}(y)$, the first variation of the disk kernel (1) with respect to a normalized source displacement $U_j$ produces, in normalized layer-$i$ velocity, the direct integral
$$
 \frac{b_j R_j^3}{R_i^3}\int \frac{\tilde f_j(y)\,U_j^-(y)\,dy}{\big(W_{0,i}(x)-(R_j/R_i)W_{0,j}(y)\big)^2}
$$
and the wall integral
$$
 \frac{b_j R_j^3}{R_i}\int \frac{\tilde f_j(y)\,U_j^+(y)\,dy}{\big(1-R_i W_{0,i}(x)\,R_j Z_{0,j}(y)\big)^2}
$$
(up to the fixed $\pm i/(2\pi)$ factor, with the minus component obtained by interchanging $Z,W$). For a general smooth injection without oddness, the zeroth-order expansion in $R_j/R_i$ yields a nonvanishing first-moment term proportional to $\int \tilde f_j(y)\,U_j(y)\,dy$, of order $b_j R_j^3/R_i^3$ in the direct part ($b_j R_j^3$ at the observer $i=0$) and $b_j R_j^3/R_i$ in the wall part. When $U_j(-y)=-U_j(y)$, the integrand $\tilde f_j(y)U_j(y)$ is odd, so this first-moment integral vanishes identically; the first surviving term carries an extra factor $(R_j/R_i)W_{0,j}(y)$ (direct) or $R_i R_j Z_{0,j}(y)$ (wall), giving the uniform bound $C b_j(R_j/R_i)^4=C b_j k_{ij}$ (and $C b_j R_j^4$ at $i=0$). Similarly, for a larger source $j<i$ acting on a smaller target $i$, central oddness of $U_j$ and $Y_{0,j}$ and central evenness of $\tilde f_j$ force the linearized source velocity to vanish identically at the origin $X=0$ (both direct $\int \tilde f_j(y)U_j^-(y)W_{0,j}(y)^{-2}\,dy=0$ and wall $\int \tilde f_j(y)U_j^+(y)\,dy=0$), so after dividing by $R_i$ the normalized interaction on layer $i$ is $O(b_j)=O(b_j k_{ij})$.

Moreover, central oddness is preserved by the linearized active evolution. Since the kernel (1) obeys $K^\pm(-X,-Y)=-K^\pm(X,Y)$ and every layer vorticity $f_k$ is centrally even, the active nonlinear vector field $\mathcal A$ satisfies $\mathcal A(\mathcal I Y)=\mathcal I\mathcal A(Y)$ (with the massless observer decoupled), and the background trajectory $Y_0(\theta)$ at $\lambda=0$ satisfies $\mathcal I Y_0(\theta)=Y_0(\theta)$ for all $\theta\in[0,1]$. Differentiating this equivariance identity at $Y_0(\theta)$ shows that $\mathcal A'(Y_0)$, $\partial_\theta\mathcal A'(Y_0)$, and $\mathcal A''(Y_0)[\cdot,\cdot]$ (as well as all their time derivatives) map centrally odd vectors to centrally odd vectors.

Write each active layer $i$ ($J\le i\le m$) as $W_i=(W_i^{\mathrm{main}},W_i^{\mathrm{pair}})$, where the old active pair chart $W_i^{\mathrm{pair}}=(\delta C_i,\delta V_i)$ is present only for $J\le i\le m/2$ (with the opposite chart at $-c_0$ determined by central oddness, $\delta C_{i,-}=-\delta C_{i,+}$ and $\delta V_{i,-}(-y)=-\delta V_{i,+}(y)$). We work strictly in the **mixed norms**: arbitrary fixed spatial Sobolev order $\|W_i^{\mathrm{main}}\|_{H^k}$ ($k\ge6$) on every main component ($J\le i\le m$), **only** the low pair-chart norm
$$
 \|W_i^{\mathrm{pair}}\|_{\mathrm{chart},6}:=|\delta C_i|+\|\delta V_i\|_{H^6(|y|\le2)}
 \qquad(J\le i\le m/2)
$$
on old active pair charts, and the Euclidean modulus $|W_0|$ at the observer. (One cannot upgrade old pair charts to arbitrary $H^k$ uniformly in $m$: for the rescaled packet density $a_{i,\mathrm{pair}}(y)=f_{i,\mathrm{pair}}(c+d_i y)$, the $H^s$ norm scales as $p_i d_i^{-2}(d_i/r_i)^{s+1}=i^{5s-289}$, which grows with $i$ once $s\ge58$—e.g. $i^6/H_m$ at $s=59$ for $m=2i$ under a centrally odd dilation of the old pair chart.)

Call a family of centrally odd active vectors smooth in the mixed norms if all main components have the prescribed finite spatial and time bounds, the old active pair charts have the bounds in $\|\cdot\|_{\mathrm{chart},6}$ with fixed time derivatives, and the passive evaluations used are uniformly smooth in their spatial variables. Any fixed finite number of main-component spatial derivatives can be requested by starting with sufficiently many spatial derivatives $k_0$ on the main components of the inputs, while old pair charts remain in $\|\cdot\|_{\mathrm{chart},6}$ throughout. Let $\mathcal U(u,v)$ denote the linearized active evolution operator solving $\partial_u\mathcal U(u,v)=\mathcal A'(Y_0(u))\mathcal U(u,v)$, $\mathcal U(v,v)=I$, on the centrally odd subspace (with unconstrained observer). Fix any $j\in\{J,\dots,m\}$ and any fixed spatial order $k\ge6$ and time derivative orders $p,q\ge0$. There exists $k_0=k_0(k,p,q)\ge k$ such that for all sufficiently large $m$ (depending only on $k,p,q$), if $E(v)$ is a centrally odd active vector analytic on $|v|\le\sigma_m$ satisfying
$$
 \|\partial_v^{q'} E_i^{\mathrm{main}}(v)\|_{H^{k_0}}\le C_{k_0,q'}\,k_{ij}\quad(J\le i\le m),\qquad
 \|\partial_v^{q'} E_i^{\mathrm{pair}}(v)\|_{\mathrm{chart},6}\le C_{q'}\,k_{ij}\quad(J\le i\le m/2),\qquad
 |\partial_v^{q'} E_0(v)|\le C_{q'}\,R_j^4
$$
for $0\le q'\le q$, then its evolved vector $W(u,v)=\mathcal U(u,v)E(v)$ remains centrally odd and satisfies, on the product of closed disks $|u|,|v|\le\sigma_m$,
$$
 \begin{aligned}
 \|\partial_u^p\partial_v^q W_i^{\mathrm{main}}(u,v)\|_{H^k}&\le C_{k,p,q}\,k_{ij}&&(J\le i\le m),\\
 \|\partial_u^p\partial_v^q W_i^{\mathrm{pair}}(u,v)\|_{\mathrm{chart},6}&\le C_{p,q}\,k_{ij}&&(J\le i\le m/2),\\
 |\partial_u^p\partial_v^q W_0(u,v)|&\le C_{p,q}\,R_j^4 .
 \end{aligned}
$$
If in addition $\partial_\theta E(v)$ is centrally odd and satisfies
$$
 \|\partial_v^{q'}\partial_\theta E_i^{\mathrm{main}}(v)\|_{H^{k_0}}\le C_{k_0,q'}\,b_m k_{im},\qquad
 \|\partial_v^{q'}\partial_\theta E_i^{\mathrm{pair}}(v)\|_{\mathrm{chart},6}\le C_{q'}\,b_m k_{im}\quad(i\le m/2),\qquad
 |\partial_v^{q'}\partial_\theta E_0(v)|\le C_{q'}\,b_m R_m^4
$$
for $0\le q'\le q$, then $\partial_\theta W(u,v)$ is centrally odd and satisfies
$$
 \begin{aligned}
 \|\partial_u^p\partial_v^q\partial_\theta W_i^{\mathrm{main}}(u,v)\|_{H^k}&\le C_{k,p,q}\,b_m k_{im}&&(J\le i\le m),\\
 \|\partial_u^p\partial_v^q\partial_\theta W_i^{\mathrm{pair}}(u,v)\|_{\mathrm{chart},6}&\le C_{p,q}\,b_m k_{im}&&(J\le i\le m/2),\\
 |\partial_u^p\partial_v^q\partial_\theta W_0(u,v)|&\le C_{p,q}\,b_m R_m^4 .
 \end{aligned}                                                   \tag{15a}
$$

Two structural properties isolate the old pair charts strictly inside $\|\cdot\|_{\mathrm{chart},6}$ throughout the proof of (15a):

1. *Old-pair local Cauchy operator with $H_m^{-1}$ retained and separated gap regimes:* On an old active pair chart $i\le m/2$ ($i<m$, so there is no explicit $\theta$-dependence), the local planar Cauchy term in normalized time $u=H_m t$ carries the factor $H_m^{-1}$: it equals $\frac{1}{H_m}\big(C_{V_{0,i}}a_{i,\mathrm{pair}}(y)-C_{V_{0,i}}a_{i,\mathrm{pair}}(0)\big)$ in the $V_i$-equation and $\frac{d_i}{H_m}C_{V_{0,i}}a_{i,\mathrm{pair}}(0)$ in the $C_i$-equation (denote this pair-chart operator by $\frac{1}{H_m}\mathcal C_i^{\mathrm{pair}}(V_{0,i})$). By (10), $\|V_{0,i}-A_i y\|_{H^6}\le C b_i$, which is $o(\delta_i)$ in both regimes below, so the crude $H^6$ estimate (5) applies at $s=6$ with $\|a_{i,\mathrm{pair}}\|_{H^5}\le\|a_{i,\mathrm{pair}}\|_{H^6}\le C i^{-259}$ from (9) (and $H^6(|y|\le2)\hookrightarrow L^\infty$, $d_i\le1$). Hence for every fixed variation order $r\ge0$,
$$
 \frac{1}{H_m}\big\|D^r\mathcal C_i^{\mathrm{pair}}(V_{0,i})\big\|_{(H^6)^r\to\mathrm{chart},6}
 \le C_r\,H_m^{-1}\,\delta_i(u)^{-r-1}\,i^{-259} .
$$
Using $b_i=(i H_m)^{-1}$ (so $H_m^{-1}i^{-259}=i^{-258}b_i$) and separating the two gap regimes of (14):
   - *Regime $J\le i\le\sqrt m$:* By (14), $\sum_{i\le\ell<m}b_\ell\ge\frac{1}{H_m}\sum_{\sqrt m<\ell<m}\ell^{-1}\ge c_0>0$, so the projection gap has a fixed positive lower bound $\delta_i(u)\ge c_0$. Therefore
     $$
      C_r\,H_m^{-1}\,\delta_i(u)^{-r-1}\,i^{-259}\le C_r'\,H_m^{-1}\,i^{-259}=C_r'\,i^{-258}\,b_i\le C_r'\,b_i .
     $$
   - *Regime $\sqrt m<i\le m/2$:* By (14), $\sum_{i\le\ell<m}b_\ell\ge\frac{1}{H_m}\sum_{m/2<\ell<m}\ell^{-1}\ge c'/H_m$, so $\delta_i(u)\ge c'/H_m$. Therefore
     $$
      C_r\,H_m^{-1}\,\delta_i(u)^{-r-1}\,i^{-259}
      \le C_r''\,H_m^{-1}\,H_m^{r+1}\,i^{-259}
      = C_r''\,H_m^{r+1}\,i^{-258}\,b_i
      \le C_r''\,(\log m)^{r+1}\,m^{-129}\,b_i
      = o_r(b_i)
     $$
     for all sufficiently large $m$ (depending only on the fixed order $r$, since $H_m=O(\log m)$ and $i>\sqrt m$).
   Thus for every fixed $r\ge0$, the old-pair local operator and its $r$-th Fréchet derivative have norm at most $C_r b_i$ in $\|\cdot\|_{\mathrm{chart},6}$, incurring **zero spatial derivative loss** on old pair charts.
2. *Separated interactions require only low norms on old pair charts:* Every interaction between separated components—distinct layers $\ell\ne i$, main component and old pair charts on the same layer $i$, the observer $i=0$, or recent passive labels near $\pm c_0$—is spatially analytic in the target evaluation label and depends on source motions only through their low norms (on an old pair chart, only through $\|(\delta C_i,\delta V_i)\|_{L^\infty}\le C\|\delta W_i^{\mathrm{pair}}\|_{\mathrm{chart},6}$). Conversely, any separated field evaluated on an old pair chart $i\le m/2$ is analytic on a fixed neighborhood of $|y|\le2$, so its evaluation and all fixed variations in source and target motions are bounded in $\|\cdot\|_{\mathrm{chart},6}$ solely by the low norms (using the $H^6$ algebra property and analytic composition). In particular, no separated interaction ever requires $H^k$ ($k>6$) on an old pair chart.

We now prove (15a) in three steps:

*Step 1 ($p=q=0$ for $W$, $\partial_\theta Y_0$, and fixed $u$-derivatives of $Y_0,\partial_\theta Y_0$).* For $W$ itself, weighted Gronwall on the centrally odd subspace in the low norms ($H^6$ on main components, $\|\cdot\|_{\mathrm{chart},6}$ on old pair charts, $|\cdot|$ at $i=0$)—using $k_{i\ell}k_{\ell j}\le k_{ij}$, $\sum b_\ell=1$, the integrable main-component diagonal factor $b_i\delta_i^{-2}$, and the old-pair two-regime $r=1$ bound $\le C b_i$—gives $\|W_i^{\mathrm{main}}\|_{H^6}\le C k_{ij}$, $\|W_i^{\mathrm{pair}}\|_{\mathrm{chart},6}\le C k_{ij}$ ($i\le m/2$), and $|W_0|\le C R_j^4$. This already proves the old-pair spatial bound for $p=q=0$. Freezing the separated interactions at their actual values (whose analytic norms on every main component depend only on the low norms already proved), the linear Section 3 iteration (6)–(8) applied **only on main components** ($J\le i\le m$) upgrades this to $\|W_i^{\mathrm{main}}\|_{H^k}\le C_k k_{ij}$ uniformly in $\delta_i$ in either time direction; passing $v\to0\to u$ along radial segments covers the product of closed disks.

The same two-step argument applies to the centrally odd variation $\partial_\theta Y_0$. Its explicit source resides solely on layer $m$ (which has $m>m/2$, hence only its main component at $\lambda=0$); by the **smooth local estimate of Section 3** on main component $m$, this explicit source is $O_k(b_m)$ independently of $\delta_m\asymp K_0 b_m$, while its separated effect on every other active component (main or old pair chart) is analytic with norm $O(b_m k_{im})$. Weighted Gronwall in low norms followed by the linear Section 3 iteration (6)–(8) **on main components only** yields $\|\partial_\theta Y_{0,i}^{\mathrm{main}}\|_{H^k}\le C_k b_m k_{im}$ ($J\le i\le m$), $\|\partial_\theta Y_{0,i}^{\mathrm{pair}}\|_{\mathrm{chart},6}\le C b_m k_{im}$ ($J\le i\le m/2$), and $|\partial_\theta Y_{0,0}|\le C b_m R_m^4$. Differentiating $Y_0'=\mathcal A(Y_0)$ and $(\partial_\theta Y_0)'=\mathcal A'(Y_0)\partial_\theta Y_0+(\partial_\theta\mathcal A)(Y_0)$ inductively in $u$—evaluating main-component local terms by the smooth local estimate of Section 3 (at fixed finite spatial loss per order), old-pair local terms in $\|\cdot\|_{\mathrm{chart},6}$ by the two-regime $H_m^{-1}$ bound above (at zero spatial loss, for $m$ sufficiently large depending on $p$), and separated terms by the analytic weight algebra (noting that $\partial_u^{p'}\partial_\theta B_i=O(b_m k_{im})$, since outer layers $\ell<i$ contribute $b_\ell b_m k_{\ell m}\le b_\ell b_m k_{im}$ and wall linear terms contribute $b_\ell R_\ell^4\cdot b_m k_{\ell m}=b_\ell b_m R_m^4\le b_\ell b_m k_{im}$, plus $b_m R_m^4\le b_m k_{im}$ explicitly at $\ell=m$)—gives the same mixed-norm bounds for $\partial_u^p Y_0$ and $\partial_u^p\partial_\theta Y_0$ for every fixed $p\ge0$.

*Step 2 ($p=q=0$ for $\partial_\theta W$).* Differentiate $\partial_u W=\mathcal A'(Y_0)W$ in $\theta$:
$$
 \partial_u(\partial_\theta W)=\mathcal A'(Y_0)(\partial_\theta W)+F,\qquad
 F:=(\partial_\theta\mathcal A'(Y_0))W .
$$
Both $\partial_\theta W(v,v)=\partial_\theta E(v)$ and $F$ are centrally odd. We verify $\|F_i^{\mathrm{main}}\|_{H^k}\le C_k b_m k_{im}$ ($J\le i\le m$), $\|F_i^{\mathrm{pair}}\|_{\mathrm{chart},6}\le C b_m k_{im}$ ($J\le i\le m/2$), and $|F_0|\le C b_m R_m^4$:
1. *Separated interactions (off-diagonal $\ell\ne i$, and cross-component main$\leftrightarrow$old-pair on layer $i$):* By central oddness of $W$ and $\partial_\theta Y_0$ and Property 2 above, the explicit layer-$m$ mass variation ($\ell=m$) has size $C_k b_m k_{im} k_{mj}\le C_k b_m k_{im}$ (and $C b_m R_m^4$ at $i=0$), while path variations through $\partial_\theta Y_{0,i}$ or $\partial_\theta Y_{0,\ell}$ have size $C_k b_\ell k_{i\ell}(b_m k_{im}+b_m k_{\ell m})(k_{ij}+k_{\ell j})\le C_k b_\ell b_m k_{im}$ (and $C b_\ell R_\ell^4(b_m R_m^4+b_m k_{\ell m})(R_j^4+k_{\ell j})\le C b_\ell b_m R_m^4$ at $i=0$) by $k_{i\ell}k_{\ell m}\le k_{im}$, $R_\ell^4 k_{\ell m}=R_m^4$, and $k_{ab}\le1$; summing over $\ell$ gives $O_k(b_m k_{im})$ on main components, $O(b_m k_{im})$ in $\|\cdot\|_{\mathrm{chart},6}$ on old pair charts, and $O(b_m R_m^4)$ at $i=0$.
2. *Diagonal local term on main component $i$ ($J\le i\le m$, including $i=m$ at $\delta_m\asymp K_0 b_m$):* For $i<m$, only $b_i D^2 C_{Y_{0,i}}[a_i](\partial_\theta Y_{0,i}^{\mathrm{main}},W_i^{\mathrm{main}})$ appears; for $i=m$, both $b_m D C_{Y_{0,m}}[a_m](W_m^{\mathrm{main}})$ and $b_m\theta D^2 C_{Y_{0,m}}[a_m](\partial_\theta Y_{0,m}^{\mathrm{main}},W_m^{\mathrm{main}})$ appear. Using the crude bound (5) at $i=m$ would give $b_m\delta_m^{-2}$ and $b_m^2\delta_m^{-3}$, whose radial integrals are $O(1/K_0)$ and would lose $b_m$. Instead, because $Y_{0,i}^{\mathrm{main}}$, $W_i^{\mathrm{main}}=O_{k+r}(k_{ij})$, and $\partial_\theta Y_{0,i}^{\mathrm{main}}=O_{k+r}(b_m k_{im})$ are already uniformly bounded in every fixed high spatial order $H^{k+r}$, the **smooth local estimate of Section 3** (independent of $\delta_i$, at fixed finite spatial loss $r$) bounds these terms in $H^k$ by $C_k b_m=C_k b_m k_{mm}$ at $i=m$ and $C_k b_i b_m k_{im}$ at $i<m$.
3. *Diagonal local term on old active pair chart $i$ ($J\le i\le m/2$):* Here $i<m$ (no explicit $\theta$-variation), leaving only $\frac{1}{H_m}D^2\mathcal C_i^{\mathrm{pair}}(V_{0,i})(\partial_\theta V_{0,i},W_i^{\mathrm{pair}})$. By Property 1 at $r=2$ (retaining $H_m^{-1}$ and separating $i\le\sqrt m$ vs $\sqrt m<i\le m/2$), its $\|\cdot\|_{\mathrm{chart},6}$ norm is at most $C b_i\|\partial_\theta V_{0,i}\|_{H^6}\|W_i^{\mathrm{pair}}\|_{\mathrm{chart},6}\le C b_i(b_m k_{im})k_{ij}\le C b_i b_m k_{im}$.

With these mixed-norm bounds for $F$ established, weighted Gronwall in the low norms—using (5) only on the homogeneous main-component diagonal $b_i\theta_i D C_{Y_{0,i}}[a_i](\partial_\theta W)_i^{\mathrm{main}}$ (with radial integral $\le C/K_0$) and Property 1 at $r=1$ ($\le C b_i$) on old pair charts—gives $\|\partial_\theta W_i^{\mathrm{main}}\|_{H^6}\le C b_m k_{im}$, $\|\partial_\theta W_i^{\mathrm{pair}}\|_{\mathrm{chart},6}\le C b_m k_{im}$ ($i\le m/2$), and $|\partial_\theta W_0|\le C b_m R_m^4$. Freezing the separated interactions and $F$, the linear Section 3 iteration (6)–(8) applied **only on main components** ($J\le i\le m$) upgrades $\|\partial_\theta W_i^{\mathrm{main}}(u,v)\|_{H^k}\le C_k b_m k_{im}$ uniformly in $\delta_i$ on the product of closed disks.

*Step 3 (Fixed time derivatives $\partial_u^p\partial_v^q$ in the mixed norms).*
- *$u$-derivatives ($\partial_u^p$):* Differentiate $\partial_u W=\mathcal A'(Y_0)W$ and $\partial_u(\partial_\theta W)=\mathcal A'(Y_0)(\partial_\theta W)+(\partial_\theta\mathcal A'(Y_0))W$ inductively in $u$. On every **main component** $i$ ($J\le i\le m$, including $i=m$ at $\delta_m\asymp K_0 b_m$), evaluate every multilinear local term $b_i\theta_i D^r C_{Y_{0,i}}[a_i](\cdots)$ by the **smooth local estimate of Section 3** (never (5), which would lose powers of $\delta_m^{-1}\asymp b_m^{-1}$), losing finitely many spatial derivatives per order $p$. On every **old active pair chart** $i$ ($J\le i\le m/2$, $i\ne m$), evaluate every local multilinear term $\frac{1}{H_m}D^r\mathcal C_i^{\mathrm{pair}}(V_{0,i})[\cdots]$ ($1\le r\le p+1$) strictly in $\|\cdot\|_{\mathrm{chart},6}$ by Property 1 (retaining $H_m^{-1}$ and separating $i\le\sqrt m$ vs $\sqrt m<i\le m/2$), incurring zero spatial derivative loss for all sufficiently large $m$ depending only on the fixed order $p$. Separated interactions depend only on the already obtained lower-order mixed norms by Property 2, preserve central oddness and the weight algebra, and every summand in $\partial_u^p(\partial_\theta W)$ contains either a lower-order factor $\partial_u^{p'}\partial_\theta W$ (weight $b_m k_{im}$), a factor $\partial_u^{p'}\partial_\theta Y_0$ (weight $b_m k_{im}$), or an explicit $\theta$-derivative at layer $m$ (carrying $b_m k_{im}$). Induction in $p$ proves the $\partial_u^p$ bounds in (15a) for all fixed $p\ge0$.
- *$v$-derivatives ($\partial_v^q$):* From $\partial_v\mathcal U(u,v)=-\mathcal U(u,v)\mathcal A'(Y_0(v))$ we have $\partial_v^q W(u,v)=\mathcal U(u,v)E^{(q)}(v)$, where $E^{(0)}=E$ and $E^{(q+1)}(v)=\partial_v E^{(q)}(v)-\mathcal A'(Y_0(v))E^{(q)}(v)$. At each step, $\mathcal A'(Y_0(v))$ and $\partial_\theta\mathcal A'(Y_0(v))$ preserve central oddness; evaluating the main-component local terms (including $i=m$ at $\delta_m(v)\asymp K_0 b_m$) by the **smooth local estimate of Section 3**, the old-pair local terms ($i\le m/2$) strictly in $\|\cdot\|_{\mathrm{chart},6}$ by Property 1 (with $r\le q+1$, zero spatial loss), and the separated terms by Property 2 preserves the mixed-norm bounds for $E^{(q)}(v)$ (weights $k_{ij}$ and $R_j^4$) and $\partial_\theta E^{(q)}(v)$ (weights $b_m k_{im}$ and $b_m R_m^4$), with finite spatial derivative loss per order $q$ **only on main components**. Applying the $\partial_u^p$ and $\partial_\theta$ bounds for $\mathcal U(u,v)$ to $E^{(q)}(v)$ proves (15a) for all fixed $k\ge6$ and $p,q\ge0$ (for all sufficiently large $m$ depending only on $k,p,q$). Throughout, at $\lambda=0$ the passive pairs may be omitted from the active linear evolution, since they exert no force.


## 5. Separation of the recent contact times

In this section $\lambda=0$. For a recent pair in the cluster at $c_0$, evaluate the passive motion at the two exact centers in (4), in units of $R_j$. Write
$$
  Q_j(u)=\frac{Z_{j,+}(u)-Z_{j,-}(u)}{d_j e},\qquad
  P_j^\circ(u)=\frac{W_{j,+}(u)-W_{j,-}(u)}{d_j\bar e}.
$$
Both are real on the imaginary axis, by the interchange of the two labels under reflection, time reversal, and real-time conjugation. They are conjugates at conjugate times. Put
$$
 v_*=i\sigma_m,\quad
 q_j^*=Q_j(v_*),\quad
 a_j^*=-\frac{d}{dr}Q_j(ir)\bigg|_{r=\sigma_m},\quad
 \tau_j=\sigma_m+q_j^*/a_j^* .
$$
Use $\theta=1$ at $j=m$ in these definitions. At earlier recent indices any $\theta\in[0,1]$ is allowed. The following estimates hold uniformly, with positive constants independent of sufficiently large $L$:
$$
 \begin{aligned}
 &a_j^*\asymp1,\qquad P_j^\circ(v_*)\asymp1,\\
 &q_j^*\asymp \Delta_j:=K_0 b_m+(m-j)b_m,\\
 &\tau_j-\tau_m\ge c(m-j)b_m \quad(j<m),\\
 &|Q_j(u)|\ge c(\Delta_j+|u-v_*|)\quad (|u|\le\sigma_m).
 \end{aligned}                                                  \tag{16}
$$
Also $|\partial_\theta Q_j|+|\partial_\theta P_j^\circ|\le C b_m k_{jm}$ on the disk, with the same estimate on any fixed number of derivatives, by (15) in the normalized pair chart.

Here are details of the comparison. At $\theta=1$ introduce $A_{m+1}$ by the same rule as $A_i$, now including the entire layer $m$ in the planar part. For $j>m/2$ the two probe trajectories and their spatial derivatives near $c_0$ are approximated by $A_{j+1}$ to within
$$
                   C b_0^2 b_j+C(b_0)e^{-4L} b_j .             \tag{17}
$$
For the field driving this chart, expand the contributions of layers $k\le j$ about zero, now including the main component on layer $j$. The field is odd, and the error in its derivative is at most $C b_0^2 b_j$ by the separated series. The wall term has the same bound. The inner source layers contribute at most $C(b_0)e^{-4L} b_j$ by their zero masses. Apply the integral equation for the spatial derivative of the passive chart. This proves (17) on a small ball about $c_0$, including for normalized differences, and for a fixed number of time derivatives by the preceding smooth estimates. The first constant is uniform as $b_0$ decreases, since only the separated outer fields enter it.

The difference quotient (12) holds also for $i=m$ at $\theta=1$. On $u=i\sigma_m$ its limiting effect on $Z(e)/e$ is strictly negative, since $M_{11}(iT)-\operatorname{Im} M_{12}(iT)=0$ with strictly negative radial derivative. First choose $b_0$ sufficiently small in (17), then $L$ sufficiently large. It follows that $q_j^*-q_{j+1}^*\ge c b_j$ for adjacent recent indices at $\theta=1$, and the differences of the slopes are $O(b_j)$. At $m$ the gap follows from (13) and the bounded $O(b_m)$ difference from $A_m$, taking $K_0$ sufficiently large. For $j<m$ the change with $\theta$ costs at most $C b_m e^{-4L(m-j)}$. Since all recent $s_j\to1$ uniformly, all slopes and complementary projections tend to their strictly positive limits at (3). This proves the first three lines in (16), using $q_m^*=O(K_0 b_m)$ for the comparison of the tangent roots. Near $v_*$ the linear Taylor polynomial of $Q_j$ is $q_j^*+i a_j^*(u-v_*)$, with root $i\tau_j$ outside the disk. Its modulus is bounded below by $c(\Delta_j+|u-v_*|)$ on the disk. The quadratic remainder is absorbed in a fixed small neighborhood. On the remainder of the disk use convergence to the limiting projection, which is nonzero there. This proves (16). All choices of large fixed constants in Sections 4 and 5 can be made by first fixing the angular profile, then $b_0$, then the uniform bounds for $L$ sufficiently large, and finally $K_0$. Increasing $L$ further preserves these choices.

One other consequence is needed for summation. With $\sigma_m$ defined by (13) on the reference truncations, put $D_m=H_m/\sigma_m$. For fixed positive $c_1,C_1$ independent of large $L$,
$$
              c_1 b_m\le \log(D_{m+1}/D_m)\le C_1 b_m
                     \qquad(m\text{ sufficiently large}).       \tag{18}
$$
To see this, compare the two last reference matrices at the same physical time on the smaller of the two physical disks. After rescaling the time variables the differential equations use identical physical coefficients on common layers except for at most one probe index where the recent cutoff changes. The latter has size $O(m^{-259}/H_m)$ in the low-norm equation before inversion, even allowing for constant factors from $m/2$. Its effect is $o(b_m)$ by (5), (14) and weighted stability. One can make this comparison on the common disk by direct subtraction, or by varying that probe and the last layer as in Section 4.3. The addition of layer $m+1$ changes the earlier normalized trajectories by $O(b_{m+1} k_{i,m+1})$ by (15), hence the old last affine matrix by $O(e^{-4L} b_m)$, including the new wall term. The new last matrix differs from that matrix by the increment of the planar strain of layer $m$, as in (12). At the common imaginary endpoint both normalized variables tend to $iT$. The increment of the relevant modulus is between $c b_m$ and $C b_m$, while the difference of stopping gaps $K_0(b_m-b_{m+1})$ is $o(b_m)$. Thus the new physical stopping radius is smaller, and the physical radial derivative on the interval between endpoints is comparable with $H_m$ by (11). This proves (18).


## 6. Expansion in the recent probes

Let $X_0(\theta,\lambda;u)$ be the observer trajectory in these variables. The difference of interest is $X_0(1,1;u)-X_0(0,1;u)$. By (15) its expansion in $\lambda$ through degree two has remainder on $|u|\le\sigma_m$ at most
$$
                           C R_m^4 m^{-675}.                     \tag{19}
$$
Indeed apply Cauchy's estimate to the *difference* on the circle $|\lambda|=m^{225}$.

We separate the terms of degree at most two into a smooth part and a mutual term. Below, smoothness in a time variable means a bound on all derivatives up to any prescribed fixed order on the closed disk. Let $Y$ comprise the main components, old pairs and observer, and $V$ the recent passive labels. Schematically the equations are
$$
     Y'=\mathcal A(Y)+\lambda\mathcal B(Y,V),\qquad
     V'=\mathcal D(Y,V)+\lambda\mathcal E(Y,V).
$$
Here $\mathcal D$ is the evaluation of the background at each individual recent label. Put subscripts $0,1,2$ on the unknowns to indicate the coefficients of $\lambda$. With the operators on the right evaluated at the zeroth solution,
$$
 \begin{aligned}
 Y_1'&=\mathcal A'Y_1+\mathcal B,\\
 V_1'&=\mathcal D_V V_1+\mathcal D_Y Y_1+\mathcal E,\\
 Y_2'&=\mathcal A'Y_2+\tfrac12\mathcal A''[Y_1,Y_1]
                           +\mathcal B_Y Y_1+\mathcal B_V V_1 .
 \end{aligned}                                                   \tag{20}
$$
All positive-degree initial values vanish. The only terms we call mutual are the pieces of $\mathcal E$ in which a packet in (4) acts via the direct planar kernel on the other packet at the same cluster, followed by the two linear evolutions in (20). The reverse action is included. The two clusters are grouped together to preserve central oddness.

We verify explicitly that every injection, passive transfer, and mixed variation in (20) preserves the central-oddness restriction $U(-y)=-U(y)$ of Section 4.3 (on both active layers $Y$ and passive recent labels $V$, pairing each label $y$ in the $+c_0$ cluster with $-y$ in the $-c_0$ cluster, while the massless observer $X_0$ is unconstrained):
- Because $K^\pm(-X,-Y)=-K^\pm(X,Y)$ and all packet and mass-correction vorticities are centrally even, all four nonlinear operators satisfy $\mathcal A(\mathcal I Y)=\mathcal I\mathcal A(Y)$, $\mathcal B(\mathcal I Y,\mathcal I V)=\mathcal I\mathcal B(Y,V)$, $\mathcal D(\mathcal I Y,\mathcal I V)=\mathcal I\mathcal D(Y,V)$, and $\mathcal E(\mathcal I Y,\mathcal I V)=\mathcal I\mathcal E(Y,V)$ on the layer coordinates.
- At the centrally odd background $(Y_0(\theta),V_0(\theta))$, differentiating these equivariance identities (in $Y,V$ and in $\theta$) shows that $\mathcal B(Y_0,V_0)$, $\mathcal E(Y_0,V_0)$, and their $\theta$-derivatives are centrally odd; that $\mathcal A'$, $\mathcal B_Y$, $\mathcal B_V$, $\mathcal D_Y$, and $\mathcal D_V$ (and their $\theta$-derivatives) commute with $\mathcal I$; and that the second variation obeys $\mathcal A''(Y_0)[\mathcal I U,\mathcal I\tilde U]=\mathcal I\mathcal A''(Y_0)[U,\tilde U]$.
- In particular, in (20), $Y_1$ (driven by $\mathcal B$ from $Y_1(0)=0$) and $\partial_\theta Y_1$ are centrally odd. For the passive equation, $\mathcal D(Y_0,-X)=-\mathcal D(Y_0,X)$ implies that its spatial Jacobian is centrally even, $\mathcal D_V(Y_0,-X)=\mathcal D_V(Y_0,X)$, so the passive fundamental matrix $\Phi_j(v,s;y)$ satisfies $\Phi_j(v,s;-y)=\Phi_j(v,s;y)$ and maps every centrally odd passive displacement to a centrally odd displacement.
- For the mutual splitting $\mathcal E=\mathcal E_{\mathrm{mut}}+\mathcal E_{\mathrm{smooth}}$, grouping the $+c_0$ cluster with the $-c_0$ cluster pairs the direct action of $b$ on $a$ with the direct action of $-b$ on $-a$; by $K^\pm(-U_a,-U_b)=-K^\pm(U_a,U_b)$, the mutual impulse at $(-a,-b)$ is the exact negative of that at $(a,b)$, so $\mathcal E_{\mathrm{mut}}$ and $\mathcal E_{\mathrm{smooth}}$ are **separately** centrally odd. Hence both the smooth and mutual pieces of $V_1$ (and their $\theta$-derivatives) are centrally odd.
- Consequently every forcing term in the $Y_2$ equation of (20) — $\tfrac12\mathcal A''[Y_1,Y_1]$, $\mathcal B_Y Y_1$, and $\mathcal B_V V_1$ (both smooth and mutual parts, and their $\theta$-derivatives) — is centrally odd on all active layers, so the weighted evolution rule (15a) of Section 4.3 applies to every step of (20).

For the remaining (non-mutual) part the observer difference has smooth norm at most $C_N R_m^4$ through any fixed order $N$ (in particular $N=640$ used below in (28), for all sufficiently large $m$ depending only on $N$). To verify that every forcing term in (20) satisfies the **mixed-norm hypotheses** of (15a) through fixed time order $N$:
- *Forcing $\mathcal B$ and solution $Y_1$:* The direct variation $\mathcal B(Y_0,V_0)$ consists of the recent probe packets ($j>m/2$, near $\pm c_0$) together with their zero-mass corrections on the main annuli of layers $j>m/2$. Every term in $\mathcal B$ is strictly separated from every old active pair chart $i\le m/2$ (since $j>m/2\ge i$), so $\mathcal B_i^{\mathrm{pair}}$ and $\partial_\theta\mathcal B_i^{\mathrm{pair}}$ are spatially analytic on $|y|\le2$ and bounded in $\|\cdot\|_{\mathrm{chart},6}$ together with all fixed time derivatives up to order $N$. On every main component $i$ ($J\le i\le m$), separated interactions are spatially analytic in arbitrary fixed $H^{k_0}$ while the same-layer mass correction (for $i>m/2$) is bounded in $H^{k_0}$ by the **smooth local estimate of Section 3** (independently of $\delta_i$, including $i=m$). Both $\mathcal B$ and $\partial_\theta\mathcal B$ are centrally odd, with $\partial_\theta\mathcal B$ carrying weights $b_m k_{im}$ on active layer $i$ (combining explicit layer-$m$ variation and implicit variations $\sum_{j>m/2}b_j k_{ij}(b_m k_{im}+b_m k_{jm})=O(b_m k_{im})$) and $b_m R_m^4$ at $i=0$. Representing $Y_1(u)=\int_0^u\mathcal U(u,v)\mathcal B(v)\,dv$ and differentiating up to $N$ times in $u$ via the mixed-norm rule (15a) (taking $j=J$, where $k_{iJ}=1$, so every boundary and integrand term $\partial_u^a\big((\partial_u^b\mathcal U)(u,u)\mathcal B(u)\big)$ and $\int_0^u\partial_u^p\mathcal U(u,v)\mathcal B(v)\,dv$ is bounded uniformly) shows that $\partial_u^p Y_1$ and $\partial_u^p\partial_\theta Y_1$ ($0\le p\le N$) satisfy the mixed-norm bounds ($H^k$ on main components, $\|\cdot\|_{\mathrm{chart},6}$ on old pair charts $i\le m/2$, $|\cdot|$ at $i=0$), with $\partial_\theta Y_1$ weighted by $b_m k_{im}$ ($b_m R_m^4$ at $i=0$).
- *Passive forcing $\mathcal D_Y Y_1$, non-mutual $\mathcal E$, and $V_1$:* Because the recent passive labels near $\pm c_0$ ($j>m/2$) are strictly separated from every active component, $\mathcal D_Y Y_1$ and the separated terms in $\mathcal E$ (and their $\theta$- and fixed time derivatives through order $N$) depend on $Y_0,Y_1$ solely through their low norms (only $\|\cdot\|_{\mathrm{chart},6}$ on old pair charts, by Property 2 of Section 4.3). For the self-interaction within one packet use coordinates of that packet, dividing differences of passive positions by $r_j$. The maps in those coordinates are smooth perturbations of the affine map, of size $O(b_j)$ for their nonlinear comparison as in (10), since the passive flow there is driven by separated fields. The smooth estimate of Section 3 applies, with prefactor $O(p_j/(H_m r_j))$ in the normalized layer coordinates. Any $\theta$ derivative of this map of differences is bounded by $C b_m k_{jm}$ by spatial differentiation of the passive flow. Thus the non-mutual part of $V_1$ (and $\partial_\theta V_1$) is centrally odd and bounded with all fixed time derivatives through order $N$ at the integration labels (with $\partial_\theta V_{1,j}$ weighted by $b_m k_{jm}$), where only its values and time derivatives are needed in $\mathcal B_V$.
- *Forcing $G_2:=\tfrac12\mathcal A''[Y_1,Y_1]+\mathcal B_Y Y_1+\mathcal B_V V_1$ and $Y_2$:* By central oddness and mass preservation of the packet variation, $\mathcal B_V V_1$ retains the fourth-power weight $k_{ij}$ (no $R_j^3$ first-moment term), and both $\mathcal B_Y Y_1$ and $\mathcal B_V V_1$ are strictly separated from all old active pair charts $i\le m/2$ (bounded in $\|\cdot\|_{\mathrm{chart},6}$) while using separated analyticity and the Section 3 smooth local estimate on main components ($H^{k_0}$). In $\tfrac12\mathcal A''(Y_0)[Y_1,Y_1]$ and its $\theta$- and time derivatives through order $N$: separated terms depend only on the low norms (yielding $H^{k_0}$ on main components and $\|\cdot\|_{\mathrm{chart},6}$ on old pair charts); diagonal local terms on main components ($J\le i\le m$, including $i=m$ at $\delta_m\asymp K_0 b_m$) use the **smooth local estimate of Section 3** in $H^{k_0}$; and diagonal local terms on old active pair charts ($J\le i\le m/2$, $i\ne m$) use Property 1 of Section 4.3 (retaining $H_m^{-1}$ and separating $i\le\sqrt m$ vs $\sqrt m<i\le m/2$ in (5)+(9) for $r\le N+3$), which stays strictly in $\|\cdot\|_{\mathrm{chart},6}$ with norm $\le C_N b_i$ for all sufficiently large $m$ depending only on $N$. Checking every pairing with $k_{i\ell}k_{\ell m}\le k_{im}$ and $R_\ell^4 k_{\ell m}=R_m^4$ shows that $\partial_\theta G_2$ carries weight $b_m k_{im}$ on active layer $i$ and $b_m R_m^4$ at $i=0$ through time order $N$. Applying Duhamel's formula $Y_2(u)=\int_0^u\mathcal U(u,v)G_2(v)\,dv$ with the mixed-norm rule (15a) (at $j=J$) and integrating $\partial_\theta$ over $0\le\theta\le1$ proves $|\partial_u^p(X_{0,\mathrm{smooth}}(1,1;u)-X_{0,\mathrm{smooth}}(0,1;u))|\le C_N R_m^4$ for all $0\le p\le N$ (the zeroth term is covered by (15) and the mixed-norm bounds for $\partial_u^p\partial_\theta Y_0$ in Step 1 of Section 4.3). In particular the smooth part contributes at most
$$
               C_N R_m^4\,\sigma_m^{-n}\,n^{-N}                \tag{21}
$$
to a time coefficient in $u$, by integration by parts on the circle.

### 6.1. The mutual term

We work with the plus observer component. Denote the motions in normalized coordinates of labels from the two packets at $c_0$ by $U_a,U_b$, with $a$ in the plus packet of (4) and $b$ in the minus packet. Let $Q_{ab}=(Z_a-Z_b)/(d_j e)$, $P^\circ_{ab}=(W_a-W_b)/(d_j\bar e)$. The labels are independently averaged with their unit-mass packet distributions. Both functions differ from the center values by $O(m^{-5})$ in every fixed time order since $r_j/d_j=j^{-5}$. Their $\theta$ derivatives differ correspondingly by $O(m^{-5}b_m k_{jm})$ at $j<m$. These estimates follow by the smooth passive label bounds. The lower bound in (16) therefore holds with a smaller constant at every pair of labels. The other cluster uses $-a,-b$.

For a recent layer $j$ the part of the mutual action with denominator $Z_a-Z_b$ has the following form, averaged over $a,b$:
$$
 \frac{p_j^2 R_j^4}{H_m^2}\int_0^u dv\int_0^v ds\,
                \frac{\mathcal K_j(u,v,s;a,b)}{Q_{ab}(s)} .    \tag{22}
$$
For $j=m$ we need only $\theta=1$, since at $\theta=0$ this term vanishes. For $j<m$ take the difference between the two endpoints by integrating the $\theta$ derivative. The kernel is analytic in the three variables and bounded with all prescribed derivatives independently on their disks. Its $\theta$ derivative for $j<m$ has the extra factor $C b_m k_{jm}$. The other denominator, $W_a-W_b$, gives the conjugate of the corresponding formula for the minus observer, with time conjugated.

Here are details establishing (22), its central-oddness preservation, and the uniform $C b_m k_{jm}$ bound on $\partial_\theta\mathcal K_j$ and its $(u,v,s)$-derivatives needed in (25)–(28):
1. *Grouped centrally odd mutual injection at time $s$:* For a fixed label pair $(a,b)$ in the $+c_0$ cluster, group $(a,b)$ with its reflected pair $(-a,-b)$ in the $-c_0$ cluster. By (1) and the layer normalization, after removing the source mass $p_j$ and factoring out $(H_m d_j e\,Q_{ab}(s))^{-1}$, the mutual impulse in the minus coordinate is $v_a=-i/(2\pi)$ at $a$ and $v_b=+i/(2\pi)$ at $b$; because $K^\pm(-U_a,-U_b)=-K^\pm(U_a,U_b)$, the corresponding impulses at $(-a,-b)$ are the exact negatives $-v_a$ at $-a$ and $-v_b$ at $-b$. Hence the grouped injection satisfies $U(-y)=-U(y)$ pointwise for every $(a,b)$.
2. *Passive transfer from $s$ to $v$:* Carry the impulse from $s$ to $v$ by the passive linearized flow $\Phi_j(v,s;y)$ (with $Y=Y_0$ held fixed). Because $\mathcal D_V(Y_0,-X)=\mathcal D_V(Y_0,X)$ is centrally even, $\Phi_j(v,s;-y)=\Phi_j(v,s;y)$, so the transferred displacement $\Delta V_j(v,s)$ at $\{a,b,-a,-b\}$ remains centrally odd for all $s,v$. The recent labels near $\pm c_0$ ($j>m/2$) are strictly separated in projection from every active component on every scale; hence by Property 2 of Section 4.3, $\mathcal D(Y_0,\cdot)$ and $\partial_\theta\mathcal D(Y_0,\cdot)$ (together with all fixed time derivatives) depend on $Y_0,\partial_\theta Y_0$ solely through their low norms (only $\|\cdot\|_{\mathrm{chart},6}$ on old pair charts $i\le m/2$, never $H^k$ for $k>6$), and $\partial_\theta\mathcal D(Y_0,\cdot)$ is bounded by $C b_m k_{jm}$ (combining $b_m k_{jm}$ from layer $m$ with $b_\ell k_{j\ell}\cdot b_m k_{\ell m}\le b_\ell b_m k_{jm}$ from centrally odd variations $\partial_\theta Y_{0,\ell}$ on layers $\ell\ne m$) in every fixed spatial and time order. Thus $\Phi_j(v,s;y)$ and its mean-value spatial difference along the short segment from $b$ to $a$ (which cancels $d_j^{-1}$ after grouping $a,b$) are analytic on the product of closed disks with $O(1)$ norm and $O(b_m k_{jm})$ $\theta$-derivative through any fixed number of $(v,s)$-derivatives.
3. *Centrally odd emission $E(v,s)$ into active layers at time $v$ in the mixed norms:* Differentiating the source evaluation in $\mathcal B$ at time $v$ along the centrally odd transferred displacement $\Delta V_j(v,s)$ produces a centrally odd active vector $E(v,s)$ (after removing $p_j/H_m$, with $d_j^{-1}$ canceled by the mean-value difference between $a$ and $b$). Every active component is strictly separated in projection from the probe balls near $\pm c_0$ on layer $j>m/2$ (including layer $m$, since $R_m<R_j$ and the probes sit at distance $b_0$ from the origin), so $E(v,s)$ is spatially analytic on every active component and satisfies the mixed-norm hypotheses of (15a) through any fixed main-component spatial order $k_0$ and any fixed $(v,s)$-derivative order $(q,r)$:
   - *Outer main components ($i<j$) and observer ($i=0$):* Central oddness of $\Delta V_j$ cancels the first-moment $R_j^3/R_i^3$ (and wall $R_j^3/R_i$) terms identically, leaving weight $k_{ij}=(R_j/R_i)^4$ in $H^{k_0}$ (and $R_j^4$ at $i=0$). Its $\theta$-derivative has target-variation size $k_{ij}\cdot b_m k_{im}\le b_m k_{im}$ and source/transfer-variation size $k_{ij}\cdot b_m k_{jm}=b_m(R_j/R_i)^4(R_m/R_j)^4=b_m k_{im}$ (and $b_m R_m^4$ at $i=0$).
   - *Old active pair charts ($J\le i\le m/2$):* Because $j>m/2\ge i$, every old active pair chart is strictly an outer separated target ($i<j$). Central oddness of $\Delta V_j$ again cancels the first-moment terms, and spatial analyticity on a fixed neighborhood of $|y|\le2$ (depending on target motion only through $\|\cdot\|_{\mathrm{chart},6}$) gives directly in the low pair-chart norm
     $$
      \|\partial_v^q\partial_s^r E_i^{\mathrm{pair}}(v,s)\|_{\mathrm{chart},6}\le C_{q,r}\,k_{ij},\qquad
      \|\partial_v^q\partial_s^r\partial_\theta E_i^{\mathrm{pair}}(v,s)\|_{\mathrm{chart},6}\le C_{q,r}\,b_m k_{im},
     $$
     with no higher spatial norm on old pair charts needed.
   - *Same-layer main component ($i=j$):* Separated projections give weight $O_{k_0}(1)=O_{k_0}(k_{jj})$ in $H^{k_0}$ and $\theta$-derivative $O_{k_0}(b_m k_{jm})$.
   - *Inner main components ($j<i\le m$, including the last layer $i=m$):* Central oddness across $\{a,b,-a,-b\}$ makes $\delta_Y K^\pm(0,Y)[\Delta V_j]=0$ identically at the origin $X=0$ (since $\delta_Y K^\pm(0,-Y)[-\delta Y]=-\delta_Y K^\pm(0,Y)[\delta Y]$ in both direct and wall terms of (1)). Expanding in $X=R_i Y_{0,i}^{\mathrm{main}}$ and dividing by $R_i$ therefore yields normalized emission $O_{k_0}(1)=O_{k_0}(k_{ij})$ in $H^{k_0}$, with $\theta$-derivative $O_{k_0}(b_m k_{im})+O_{k_0}(b_m k_{jm})=O_{k_0}(b_m k_{im})$ because $j<i$ implies $k_{jm}=(R_m/R_j)^4<(R_m/R_i)^4=k_{im}$.
   The same mixed-norm bounds hold for every fixed $(v,s)$-derivative of $E(v,s)$ and $\partial_\theta E(v,s)$.
4. *Active propagation and division by $R_j^4$:* Carrying $E(v,s)$ from $v$ to $u$ by the linearized active evolution $\mathcal U(u,v)$ recovers the observer value $R_j^4\mathcal K_j(u,v,s;a,b)=(\mathcal U(u,v)E(v,s))_0$ of (20) and (22). Applying the mixed-norm weighted evolution rule (15a) of Section 4.3—using the smooth local estimates of Section 3 on main components (including the shrinking gap $\delta_m\asymp K_0 b_m$) and the two-regime $H_m^{-1}$ crude $H^6$ estimates in $\|\cdot\|_{\mathrm{chart},6}$ on old active pair charts ($i\le m/2$)—gives, for every fixed derivative order $(p,q,r)$ (and in particular all orders $p+q+r\le4$ used in (25)–(28)),
$$
 \big|\partial_u^p\partial_v^q\partial_s^r\big(R_j^4\mathcal K_j(u,v,s;a,b)\big)\big|\le C_{p,q,r}\,R_j^4,\qquad
 \big|\partial_u^p\partial_v^q\partial_s^r\partial_\theta\big(R_j^4\mathcal K_j(u,v,s;a,b)\big)\big|\le C_{p,q,r}\,b_m R_m^4 .
$$
Dividing by $R_j^4$ and using $R_m^4/R_j^4=k_{jm}$ for $j<m$ proves the uniform $O(1)$ bound on $\mathcal K_j$ and the uniform $C b_m k_{jm}$ bound on $\partial_\theta\mathcal K_j$ together with all $(u,v,s)$-derivatives needed in (25)–(28) on the product of closed disks.

At $u=v=s$ both transfers are identities. The impulse in $W$ differentiates the direct part of $K^+$, and the wall part of $K^-$. Write $z=x_1+ix_2,\ w=\bar z$ for the initial observer. Directly from (1), for the plus and minus observers respectively the kernels belonging to the **same** pole in $Q_{ab}$ satisfy
$$
 \begin{aligned}
 \mathcal K_j^+(u,u,u)&=\pi^{-2} w^{-3}\, i P^\circ_{ab}(u)+o(1),\\
 \mathcal K_j^-(u,u,u)&=-\pi^{-2} z\, i P^\circ_{ab}(u)+o(1).
 \end{aligned}                                                  \tag{23}
$$
Indeed differentiate in the source $W$ and difference the values at $a,b$. The first surviving factor in $(W_X-R_j W_a)^{-2}-(W_X-R_j W_b)^{-2}$ is $2R_j(W_a-W_b)W_X^{-3}$. The wall derivative uses $(1-Z_X R_j W_a)^{-2}$ in the same way. Physical source area, source position differentiation and the displayed difference give $R_j^4$ in total. Each cluster contributes $1/(2\pi^2)$ in magnitude, and the ratio of direction factors is $\bar e/e=i$. The higher spatial terms are uniformly small, and the observer differs from its initial position by $O(H_m^{-1})$. This proves (23), including the relative sign.


## 7. Extracting the time coefficients

For now take any fixed $0<A<B<\infty$ and the saddle range
$$
                        A L\le n b_m\le B L .                   \tag{24}
$$
We shall take $L$ sufficiently large, then let $n$ grow. Constants in the explicit main estimates below are uniform for increasing $L$. Terms tending to zero for each fixed $L$ are denoted by $o_L(1)$.

We include the coefficient argument since proximity to a complex pole alone would only imply a subsequential conclusion. Write $\sigma=\sigma_m$ and $N=n-2$. Suppress the index $j$, and put
$$
       Q_{\rm lin}(u)=q_j^*+i a_j^*(u-i\sigma)
                   =a_j^* \tau_j(1-u/(i\tau_j)).
$$
Let $F$ have bounded smooth norm on the disk. For $\ell=1,2$ one has
$$
 [u^N]\frac{F(u)}{Q_{ab}(u)^\ell}
   =\frac{F(i\sigma)\binom{N+\ell-1}{\ell-1}}
              {(a_j^* \tau_j)^\ell}(i\tau_j)^{-N}
      +\sigma^{-N}\begin{cases}o_L(1)&\ell=1,\\ O_L(1)&\ell=2.\end{cases}
                                                                  \tag{25}
$$
These errors are uniform in the recent layers and all packet labels. Indeed on the circle replacing $Q_{ab}$ by $Q_j$ costs at most $C m^{-5}\Delta_j^{-\ell}$ in angular $L^1$ by (16). After subtracting $F(i\sigma)/Q_{\rm lin}^\ell$, the remaining expression is bounded by $C(\Delta_j+|u-i\sigma|)^{1-\ell}$, and its angular derivative by $C(\Delta_j+|u-i\sigma|)^{-\ell}$. Use the Taylor remainder for $Q_j$ and (16). One integration by parts bounds the errors after factoring out $\sigma^{-N}$ by $C\log(2/\Delta_j)/N$ and $C/(N\Delta_j)$ respectively, in addition to the replacement error. This gives (25).

For the double integral $I$ in (22), differentiate twice in $u$. The result is
$$
            I''(u)=\frac{\mathcal K_j(u,u,u)}{Q_{ab}(u)}
                         +\int_0^u \frac{F(u,s)}{Q_{ab}(s)}\,ds, \tag{26}
$$
where $F$ is smooth on the product of the disks. In fact integrate the kernel in $v$ from $s$ to $u$ before differentiating. The analogous identity holds with the squared denominator after $\theta$ differentiation. For either exponent $\ell$ the integral term contributes at most $C_L\sigma^{-N}/N$ for $\ell=1$, or $C_L\sigma^{-N}$ for $\ell=2$. Differentiate that term once more. Its endpoint coefficient is bounded by (25), and the remaining integral on a radius is bounded by $C\log(C/\Delta_j)$ or $C/\Delta_j$ by (16). For the first exponent one can remove the logarithm by taking the angular mean on the circle: the average of $\int_0^\sigma(\Delta_j+|r e^{i\phi}-i\sigma|)^{-1}\,dr$ is bounded uniformly, by local integrability in two dimensions. Division by $N$ gives the assertions.

For $j=m$ use (23) and (25) in (26), dividing the coefficient by $n(n-1)$. Add the conjugated minus response with conjugate time. Since $Q_m$ and $P_m^\circ$ at $i\sigma$ are real, the resulting plus coefficient in $u$ is
$$
 \frac{R_m^4 p_m^2\,\tau_m^{-N}}{H_m^2 n(n-1)}
  \left\{\frac{P_m^\circ(i\sigma)}{\pi^2 a_m^*\tau_m}
              \big(w^{-3} i^{\,1-N}-w\,\overline{i^{\,1-N}}\big)
                  +o_L(1)\right\}.                            \tag{27}
$$
Here and below the leading term in braces has a positive real scalar multiplier bounded above and below uniformly. The averages over the two packets preserve this coefficient by the $O(m^{-5})$ errors. In changing from $\sigma^{-N}$ to $\tau_m^{-N}$ the loss is at most $\exp(C K_0 B L)$, a fixed constant for each $L$. This is why the $o_L(1)$ errors are sufficient.

For $j<m$ differentiate the integrands of (22) in $\theta$. Both the differentiated smooth factors (including all $(u,v)$-derivatives through order $4$ entering $I''$ in (26), the additional $u$-differentiation of the remainder integral in (26), and the angular integration by parts in (25)) and the denominator derivative $\partial_\theta Q_{ab}$ have the uniform extra bound $C b_m k_{jm}$ established in Sections 4.3 (eq. (15a)) and 6.1. Apply (25) and (26) to these smooth factors divided by that bound. In absolute value, including both poles, the result for the difference of coefficients is bounded by
$$
  \frac{C R_j^4 p_j^2 b_m k_{jm}}{H_m^2 n(n-1)}
             \left(n\,
                            \sup_{0\le\theta\le1}\tau_j^{-N}
                         + C_L \sigma^{-N}\right).
$$
The first term uses the actual tangent-root rates even for the differentiated pole. By (16) the total of these bounds relative to the positive prefactor of (27) is at most
$$
          C\, n b_m\sum_{\ell\ge1}\exp(-c n b_m\ell)
                    + C_L\,m b_m .                            \tag{28}
$$
We used $R_j^4 k_{jm}=R_m^4$, $p_j/p_m\le 2^{300}$ and $\tau_j/\tau_m\ge1+c(m-j)b_m$. The second term tends to zero for fixed $L$. The first can be made arbitrarily small by increasing $L$ independently of $m,n$ in (24). The remainders (19) and (21) are $o_L(1)$ on the same relative scale by choosing, for instance, 640 time derivatives in (21). Indeed $p_m^2=m^{-600}$, $n=O_L(mH_m)$ and $H_m=O(\log m)$.

For every $x\in E$ we have
$$
         |w^{-3} i^{\,1-N}-w\,\overline{i^{\,1-N}}|
                       \ge |w|^{-3}-|w|>1.
$$
For fixed $n$ this is the **same** vector for all cutoff indices in (24). Thus each difference in that range, after converting from $u$ to $t$ by multiplying by $H_m^n$, has positive projection onto this unit direction bounded below by a common positive constant times
$$
              W_{m,n}\,\frac{m^{-600}}{H_m^2 n^2}\,c_L,\qquad
                   W_{m,n}=R_m^4 D_m^n,\quad c_L>0.             \tag{29}
$$
This conclusion is uniform over the whole closed annulus.

## 8. Summation over the layers

For all sufficiently large $m$ and all $n$, (15) on the circle gives the rough bound $C W_{m,n}$ for the difference of coefficients in physical time. For the finitely many earlier truncations a bound $C_*^n$ suffices by local analyticity of the smooth finite motions, from (5) at zero. By (18),
$$
  -4L+c_1 n b_m
        \le\log(W_{m+1,n}/W_{m,n})
        \le -4L+C_1 n b_m .                                  \tag{30}
$$
Choose $A>0$ so small that $2A C_1<2$, and $B$ so large that $B c_1/2>6$. Now take $L$ large enough for (28) and the earlier estimates. The maximum of $W_{m,n}$ over sufficiently large indices is attained at some $m_*(n)\asymp_L n/\log n$, in the range (24). Indeed $b_m$ decreases, and for $n b_m\ge B L/2$ the successive ratios exceed $e^{2L}$, while for $n b_m\le 2A L$ they are at most $e^{-2L}$. Between either outer boundary of (24) and the corresponding narrower boundary there are at least $c_L n/\log n$ indices for large $n$, since $H_m=\log m+O_J(1)$. Thus the sum of the rough bounds outside (24) is at most $C_L \exp(-c_L n/\log n) W_{m_*,n}$, in addition to the finite initial term. Also $W_{m_*,n}^{1/n}\ge c_L\log n$, since $D_{m_*}\asymp H_{m_*}$ and $m_*/n=O_L(1/\log n)$. These tail bounds are negligible relative to (29) even for the single maximizing index.

Telescope the observer coefficients over $m$ and pass to the uniform limit at fixed $n$. Projection onto the direction in (27) and (29) gives the stated uniform lower bound after taking $n$th roots and reducing the positive constant. Finally rescale the vorticity by a positive constant to place its inverse-log norm within the required unit ball. Homogeneity of the jets multiplies the root bound by that same constant. Since $L_n$ is comparable with $\log n$ at large orders, this proves the claim.


## Appendix. Why the fixed-order passage only needs ordinary elliptic theory

We recall the short argument of Zhang and Cui in the cited proof for PC-90390 to make the dependence on that input explicit. For a smooth solution at any real time take the flow relative to that time and call its normalized Taylor coefficients $Y_j(x)$. Volume conservation gives $\det DX=1$. Euler gives $\operatorname{curl}((DX)^T X_t)=f_{\rm current}$, since the time derivative of the transported one-form is an exact differential. The wall gives $|X|^2=1$ on the unit circle. At order $n$ these identities determine the divergence, the curl and the normal trace of $Y_n$ from products of lower orders, with the single extra curl term $f_{\rm current}$ at order one. In the curl of $(DY_i)^T Y_j$ all second derivatives cancel. In detail, the divergence is a sum of negatives of determinants of the two first derivatives of $Y_i,Y_j$, the curl correction is a sum of $-(j/n)\operatorname{curl}((DY_i)^T Y_j)$, and the boundary lift is $-x\sum Y_i\cdot Y_j/2$, where the sums are over positive $i+j=n$. After removing the lift, solve for the field as a gradient of a Neumann potential plus a rotated gradient of a zero Dirichlet potential. Uniqueness follows from simple connectivity. The ordinary $W^{2,p}$ Poisson estimates and Hölder's inequality at doubled exponents show inductively that $Y_n$ is bounded in $W^{1,p}$ for each fixed $p>2$ by a constant depending on $n,p$ and the sup norm of the current curl. The bounds are uniform in time on compact intervals because the curl is transported.

For our smooth truncations the velocities themselves have these uniform spatial bounds at order one. Their time derivatives are bounded in $L^2$ by the energy projection of the convection term. Spatial compactness and time equicontinuity in $L^2$ give uniform compactness in space-time, since on the common compact closure of the spatial profiles in $C^0$ the $L^2$ and uniform topologies coincide. Passing to the weak equation identifies the limit by bounded-vorticity uniqueness. Log-Lipschitz uniqueness for the limiting velocity gives convergence of the particle paths. The restarted bounds on $Y_j$ through order $n+1$ imply compactness in $C^n$ in time along each particle. This proves convergence of every fixed jet to the jet of the limiting solution. Homogeneity under a positive scalar dilation of the initial curl follows by time dilation. No assertion about convergence uniformly in the order is used.

