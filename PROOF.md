# A posteriori argument for the relative-periodic path

This is the mathematical specification of the checks. The code, including its rounding bounds, is part of the argument. All inequalities below refer to upper bounds or conservative external roundings. The logs print diagnostics in round-to-nearest. No part of this calculation was formalized in a proof assistant.

## 1. Reduced equations and boundary conditions

Write $r=(q_2+q_3)/2-q_1$ and $u=(q_2-q_3)/2$ for two planar vectors. The center of mass condition gives $q_1=-2r/3,\ q_{2,3}=r/3\pm u$. Write $f(x)=x/|x|^3$. For equal unit masses the reduced equations are

$$
\ddot r=-\tfrac32(f(r+u)+f(r-u)),\qquad
\ddot u=-\tfrac12(f(r+u)-f(r-u))-\tfrac14 f(u).
$$

The kinetic energy is $|\dot r|^2/3+|\dot u|^2$. The mass matrix on the four position coordinates is $\operatorname{diag}(2/3,2/3,2,2)$. The program orders positions first, then velocities.

Use $r=(U,0)$ and $v_1=(a,v)$, so $\dot r=-3(a,v)/2$. For section I take $u=(0,1)$, $\dot u=(w,b)$. For C take $u=(1,0)$, $\dot u=(b,w)$. The unknown half time is $H=T/2$. Let $S$ reflect in the horizontal axis and reverse velocities, also interchanging bodies 2 and 3 in I. At the input it changes $(a,b)$ to $(-a,-b)$. Define $F=R_{-\theta/2}\Phi_H$. Since $SFS=F^{-1}$, the full relative return is equivalent to $Fz_+=SFz_-$ for $z_-=Sz_+$.

On each of the two nonsymmetric pieces take $a=\beta\sqrt{\sigma}$ and $b=B\sqrt{\sigma}$, with $\beta_I=1/16$, $\beta_C=9/128$. The negative sign is obtained by the involution. Solve for $(U,v,w,H,\theta,B)$. Work over the real two-dimensional algebra with $\epsilon^2=\sigma$, writing states as $c+\epsilon d$. At $\sigma>0$ these represent two ordinary flights $c\pm\sqrt{\sigma}d$. At zero the odd part is the directional derivative. For a fixed parameter both parts evolve in a nonsingular algebra as long as physical distances are positive. Rotation is applied after the half flight.

The rows below are set to zero on the rotated endpoints. The subscripts $x,y$ denote the two planar components.

| Section | Even part $c$ | Odd part $d$ |
|---|---|---|
| I | $r_y,\dot r_x,u_x,\dot u_y$ | $r_x,u_y$ |
| C | $r_y,\dot r_x,u_y,\dot u_x$ | $r_x,u_x$ |

For the symmetric pieces SI and SC fix the angle instead, put $a=b=0$ and use the even equations alone. The code pads the linear system with a trivial identity block. These four conditions say the terminal state is fixed by $S$. At $\sigma=0$ the projection of the six-equation system solves them.

For the other pieces, the rows imply equal positions and two equal velocity components in the states $Fz_+$ and $SFz_-$. Both energy and angular momentum agree. Subtract their values, factoring differences of squares using arithmetic mean velocities. Up to sign the two remaining velocity differences have a linear system with determinant $2(\dot r_y u_y+\dot u_x r_x)$ in I, and $2(\dot r_y u_x-\dot u_y r_x)$ in C, expressed using the even endpoint values with the corresponding velocity differences in body coordinates. The absolute determinants exceed 3.51 and 4.18 respectively. Thus the full states agree. Interchanging the signs of both odd input components also gives a solution, by the same calculation. In particular we may choose the sign in C that matches I.

## 2. What one patch proves

The external parameter is affine in $t\in[-1,1]$. It is either $\theta$ or $\sigma$. Each half flight is subdivided into $n=224$ equal time steps of length $H/n$. All $n$ terminal states $z_i$ and the external *unknowns* $p$ are variables. The initial state $z_0(p)$ is affine. Write $\mathcal F$ for the equations $z_i-G_i(z_{i-1},p)=0$ followed by the boundary rows, with $G_i$ the exact local flow. Norms on real coordinate vectors are maximum norms, including separate even and odd coordinates. The parameter $t$ is held fixed in this linearization.

The predictor $\bar X(t)$ is polynomial in $t$. Its six scalar polynomials are saved in hexadecimal. The node polynomials are constructed by taking the coefficient centers after each validated step. Their approximation errors are local residuals, carried into the proof. Initial guesses, numerical differentiation and the polynomial predictor iteration have no status as error bounds.

Put $D=D_X\mathcal F(\bar X,t)$. We bound the inverse action to obtain

$$
\|D^{-1}\mathcal F(\bar X,t)\|\le Y,\qquad
\|D^{-1} D_X^2\mathcal F(X,t)\|\le L
\quad\text{for }\|X-\bar X(t)\|\le10^{-8}.
$$

With $2LY<1$, the map $X\mapsto X-D^{-1}\mathcal F(X,t)$ takes the closed radius $2Y$ ball into itself and has Lipschitz constant at most $2LY$ there. Its image radius is bounded by $Y+L(2Y)^2/2$. Any two zeros within $R=\min(10^{-8},0.75/L)$ coincide by the derivative bound on the segment between them. The program requires $2Y<R$. Continuity in the parameter follows from uniform contraction or the implicit function theorem. In the actual run the maximum $2LY$ was less than 0.069.

## 3. Bounding the inverse without a dense matrix

In green.hpp, $A_i$ is the spatial derivative of the exact step at the predictor node, $b_i$ its derivative with respect to the unknown half time. The latter is the vector field at the exact step endpoint divided by $n$. Define $V_i$ as the derivative from input parameters to node $i$ obtained by the homogeneous linearized recurrence with the time column included. Denote the terminal spatial projection by $E$ and its explicit derivative in the external unknowns by $D_b$. The small border matrix is $M=EV_n+D_b$. For a polynomial candidate $W$, the check $\eta=\|I-MW\|<1$ proves invertibility. It bounds both $M^{-1}$ and $V_iM^{-1}$ by

$$
K=\frac{\max(\|W\|,\max_i\|V_iW\|)}{1-\eta}.
$$

Let $P_{j,i}=A_j\cdots A_{i+1}$, $P_{i,i}=I$. Each exact factor is symplectic in mass-weighted coordinates, including in the split algebra. This follows by the two evaluations for positive $\sigma$ and by differentiation at zero. The upper bound on the absolute row sum uses $|c|+|d|$ per entry, submultiplicative because $0\le\sigma\le1$. The inverse of a prefix is a signed transposition with mass ratios bounded by 3. Hence $\|P_{j,i}\|\le 24\max(1,\max_k\|P_{k,0}\|)^2=:Q$. The suffix bounds $s_i=\|P_{n,i}\|$ are computed separately using a balanced product tree.

For inhomogeneous step bounds $e_i$ and final bound $e_b$, solving for the parameters and substituting in each node gives the following bound on the entire inverse action.

$$
K\left(e_b+\|E\|\sum_i s_i e_i\right)+Q\sum_i e_i .
$$

Apply this first to the actual residuals for $Y$, then to stepwise second derivatives and the boundary Hessian for $L$. For the rotated projection the latter is bounded by $2(1+(\|\bar z_n\|+10^{-6})/4)$. Only the steps need nonlinear dynamical estimates.

## 4. Local Taylor bounds

The following explains flight.hpp and vary.hpp. The local time variable runs from 0 to 1. For each of the three force arguments $x=r+u,r-u,u$ use $h=x\cdot x$ and $g=h^{-3/2}$. The usual harmonic recurrence follows from $2h g'=-3g h'$. Thus

$$
g_m=-h_0^{-1}\sum_{j=1}^m (1+j/(2m))h_jg_{m-j}.
$$

We sum coefficient magnitudes over time degrees. Each coefficient magnitude bounds the full parameter interval. For split scalars we add the two component bounds. For a vector coefficient of $x$ take the larger coordinate bound. Time degree $N=25$ is used for positions and velocities. The position coefficient at degree $N+1$ is also computed.

Write $X,G$ for sums through $N$ of the bounds on $x,g$ and $H_+$ for the sum for $h$ excluding the constant. Write $[a b]_{>N}$ for the omitted convolution of two retained nonnegative coefficient sequences. For a trial position tail $t_x$ in each Jacobi coordinate, the omitted part of a force argument is at most $d=2t_x$ or $t_x$ for the third argument. Sufficient upper bounds are

$$
\begin{aligned}
t_h &=2[xx]_{>N}+2d(2X+d),\\
k &=1.5\|h_0^{-1}\|,\quad k(H_++t_h)<1,\\
t_g &= k([hg]_{>N}+t_hG)/(1-k(H_++t_h)),\\
t_f &=[xg]_{\ge N}+dG+(X+d)t_g .
\end{aligned}
$$

With $\Delta=\max|H/n|$, the velocity tail is bounded by $t_v=3\Delta\max t_f/(N+1)$, using the row sums in the acceleration formula. Check $t_x\ge\max|q_{N+1}|+\Delta t_v/(N+2)$ for the four position coordinates. These majorants apply by induction on finite partial sums. The next position coefficient depends on earlier acceleration coefficients. Once positions through a given degree are bounded, the recurrence bounds the corresponding $h,g$ tails, including the term proportional to the $g$ tail on the right, which is absorbed using the strict inequality. Passing to the limit gives absolute convergence. The real squared distances are bounded below by the lower constant value of $h_c-\sqrt{\sigma}|h_d|$ minus the nonconstant time terms and the tail. The third distance is twice the norm of its argument.

For the linear variation use the tensor $gI-3 h^{-5/2}xx^\top$. Coefficients of $b=h^{-5/2}$ through $K_0=15$ follow from $2hb'=-5b h'$. The tail uses $hb=g$ with the nonconstant part of $h$ absorbed in the same manner. Ordinary omitted-product bounds give the tail for $xb$, then $xx^\top b$. Multiplication by 12 bounds the maximum absolute row sum of the assembled tail. Each variational column solves $Y''=(H/n)^2 JY$ in step time. Let $A$ bound the full sum of row norms of $J$, $F$ bound the terms of $JY$ of degree at least $K_0$ using retained $Y$ and the full tail of $J$. Then the position tail $t$ and velocity tail are bounded by

$$
t=\frac{\|Y_{K_0+1}\|+\Delta^2 F/((K_0+1)(K_0+2))}{1-\Delta^2 A/((K_0+1)(K_0+2))},
\qquad \frac{\Delta(F+A t)}{K_0+1}.
$$

All denominators used as lower bounds are tested positive. The resulting matrices enclose derivatives at the polynomial predictors, even though successive predicted nodes have nonzero local residuals.

## 5. Derivative bounds on a neighborhood

The code in second_bound.inc first assumes position displacements below $10^{-6}$ per real split component. Physical distances can then decrease by less than $10^{-5}$. Call their reduced argument lower bound $d$ (it applies to $u$ itself in the third force). In a frame with $x=(|x|,0)$, the nonzero second-derivative entries of $f$ have magnitudes 6 and 3, with multiplicities 1 and 3, divided by $|x|^4$. At third order the magnitudes are 24, 12 and 9 with multiplicities 1, 6 and 1, divided by $|x|^5$. Thus 8 and 40 suffice for Frobenius bounds with the corresponding powers.

Put $E_2=8/d^4$ and let $s_*,s^*$ bound $\sigma$ below and above. For the odd coefficient of the Hessian use the better available bound between $E_2/\sqrt{s_*}$ when $s_*>0$ and $40b/(d^2-s^*b^2)^{5/2}$ when the denominator is positive. Here $b$ bounds the length of the odd position coefficient including the tube margin. The latter estimate follows by integrating the third derivative along the segment between the two physical positions. Squared norm on that segment is at least the minimum endpoint squared norm minus $s^* b^2$. Call the odd bound $O_2$.

Multiplication in the split algebra gives the following bound on the acceleration Hessian in the maximum norm, since the argument variation has Euclidean norm at most $2\sqrt2$ and the assembly row sum is at most 3.

$$
D_2=24\max((1+s^*)E_2+2s^*O_2,\ (1+s^*)O_2+2E_2).
$$

Enlarge the acceleration Jacobian bound to $A$ by adding $10^{-6}D_2$ and the acceleration bound to $B$ by adding $10^{-6}A$. Use $v$ for a bound on initial step velocity, $\Delta$ for the enlarged step length, $t=1/n$, and $b_0=1.5$ on the first step, 1 later. Twice differentiating the integral equation with kernel $(s-u)$ on the normalized step gives

$$
\begin{aligned}
d_0&=1-\tfrac12\Delta^2 A,\\
C&=[b_0(1+\Delta)+t(v+\Delta B)]/d_0,\\
C_2&=[2t b_0+t^2 B+2t\Delta A C+\tfrac12\Delta^2 D_2 C^2]/d_0,\\
V_2&=2t A C+\Delta(A C_2+D_2 C^2).
\end{aligned}
$$

The checks require $d_0>0$ and $C\le90$. Continuation from zero input perturbation then gives displacement at most $90\cdot10^{-8}<10^{-6}$, closing the tube assumption by a first-exit argument. Use $\max(C_2,V_2)$ for the local second derivative.

## 6. Matching patches and sections

The following four covers are computed. Endpoints of the intervals are dyadic. The computation goes slightly past the required joins.

| Part | Parameter range | Patches | Upper bound on $2LY$ |
|---|---|---:|---:|
| SI | $-1\le\theta\le0$ | 10 | 0.0162 |
| I | $0\le\sigma\le7/8$ | 16 | 0.00000231 |
| C | $0\le\sigma\le15/16$ | 17 | 0.00000970 |
| SC | $-1\le\theta\le129/128$ | 31 | 0.0681 |

At adjacent patch boundaries, glue.py compares all external unknowns and every shooting node on the common time grid. Each endpoint conversion loses less than $10^{-14}$ before decimal output. The code allocates $3\cdot10^{-14}$ for both conversions and parsing, checks all numbers have magnitude below 20 and uses exact fractions for the comparison. The gap plus this allowance and $2.01Y$ from the previous patch is less than 0.096 times the next uniqueness radius. The 70 joins therefore hold for the actual solutions.

At $\sigma=0$ project the even trajectory onto the symmetric system at its enclosed angle. In ends.cpp the respective distances from the symmetric predictors, including all nodes, are below $2.0\cdot10^{-17}$ and $4.1\cdot10^{-18}$. Both are smaller than the corresponding uniqueness radii, each above $7.6\cdot10^{-11}$. The attachment angles in radians are within $2\cdot10^{-15}$ of −0.982987804453503 and −0.984041647405407. Existence of the path only uses the two attachments. No uniqueness of the global continuation is assumed.

For the interior join, link.hpp tests the sign of $\theta+36\pi/115$ at two parameter values around $\sigma_I=0.8269406773793141$. The entire left enclosure is positive, the right one negative. Thus there is at least one desired rotation. All such solutions **in this bracket** are enclosed using radius $1.81\cdot10^{-15}$ in $\sigma_I$. The program uses a two-component binary enclosure of $\pi$, with an additional $10^{-31}$ radius. This can also be checked from Machin's formula and the alternating series for arctangent.

Follow the trajectory backwards from section I by applying $S_I$ to the negative-sign flight at a positive phase. Evaluations use the nearest enclosed time node, followed by a short Taylor step in either direction. A change of sign of $r_x u_y-r_y u_x$ brackets a collinearity near 0.08834266698147847 cycles before I. Rotate $r$ onto the positive horizontal axis. Order the last two masses so $u_x>0$, then divide positions by $u_x$, multiply velocities by $\sqrt{u_x}$, and divide time by $u_x^{3/2}$. These operations respect the Newtonian equations. The resulting signed $a$ determines $\sigma_C=(a/\beta_C)^2$. Recover the last parameter as $B=\beta_C b/a$. If the sign is negative the same pair of half flights is used with the labels of its two signs interchanged.

The resulting $\sigma_C$ lies within $9.1\cdot10^{-14}$ of 0.886962951338269. The maximum difference $e$ from the C predictor in the six input parameters is below $7.54\cdot10^{-14}$. To control all nodes, let $R$ be its uniqueness radius. If the preceding nodes lie in that ball, Taylor's theorem and the linear recurrence give the bound

$$
\max_j\|V_j\|\,e+Q\left(\sum_i e_i+\tfrac12 R^2\sum_i L_i\right)
<2.025\cdot10^{-11}<R
$$

for the next node, using local residuals $e_i$ and Hessian bounds $L_i$. This proves containment by induction. The transformed solution satisfies the exact C shooting equations, so uniqueness identifies it with the solution on that curve. The two sides join after a shift, rotation, scaling and possible relabeling. These may also be kept as a fixed alignment of the whole adjoining arc.

## 7. Matching the two public inputs

**First endpoint.** Use the SI polynomial at $\theta=0$. Reconstruct the physical state at phase −0.4202732859681483, multiply lengths by 0.3193711005547104, use the corresponding Newtonian velocity and period factors, and rotate by 1.934875777234226 radians. These constants specify a particular alignment, with binary64 values as read by the program. No claim is made that this alignment minimizes distance. The comparison with seed.dat includes a decimal conversion allowance of $5\cdot10^{-16}$ per state coordinate and $10^{-15}$ for time.

**Second endpoint.** Reflect the horizontal coordinate and exchange the last two labels to match the positive momentum convention. With $b_0=\sqrt6/(U+3)$, the normalized Jacobi position scalars are $(a_J,1)$, with transverse velocities $(c_J,L-a_Jc_J)$. Use

$$
a_J=b_0(U-1)/\sqrt2,\quad c_J=(3v/2+w)/\sqrt{2 b_0},\quad
L=(Uv-2w)\sqrt{b_0},\quad T_J=2H b_0^{3/2}.
$$

The SC polynomial brackets $L=0.65$ by opposite signs around $\theta=1.003511549157719$. At a crossing the differences from the printed $a_J,c_J,T_J$ are in the following outward bounds.

| Difference | Lower | Upper |
|---|---:|---:|
| $a_J-0.351891702719$ | −2.188e−11 | −2.187e−11 |
| $c_J-1.961519344674$ | 5.603e−11 | 5.605e−11 |
| $T_J-5.95736952$ | 9.696e−10 | 9.697e−10 |

The state difference uses $\sqrt{(\Delta a_J)^2+(\Delta c_J)^2+(\Delta(a_J c_J))^2}$. The Jacobi map is orthonormal on the center of mass subspace. This explicit distance is the endpoint claim. The printed row itself has a finite numerical residual.

## 8. Separate check of the interior orbit

The path proof above already establishes existence of P. The subdirectory spectrum contains an additional enclosure in the original 12 Cartesian coordinates, used for the shape events and stability. Its input box has radius $2^{-38}$ for $U,v,w,a,b,T$ and all intermediate states of both half flights. The angle is fixed by the exact rational rotation. The program same.cpp evaluates the solution from the bracket in Section 6 at every dyadic time of this second calculation. Parameter and node distances are below $6.66\cdot10^{-13}$ and $6.15\cdot10^{-13}$ respectively, strictly within $2^{-38}$. Thus the property bounds on those boxes apply to the crossing in the path. This argument requires no uniqueness claim for the second solver.

For each local step the second program encloses a tube by strict inclusion of $Z+[0,h]f(B)$ in the interior of $B$. Here $f$ denotes the ODE vector field and $Z$ the step input box. Time Taylor coefficients through degree one below the remainder are evaluated on $Z$. The remainder coefficient uses the whole tube. The remainder orders are 15 for spatial variations, 14 for vertical variations and 25 for nominal centers. It uses x87 extended and GNU binary128 arithmetic with explicit outward expansion. Square roots are checked by squaring their enclosures. Sines and cosines use a polynomial through degree 35 with $10^{-40}$ remainder allowance at arguments of absolute value below one.

**Events.** When a tube does not exclude zero oriented area, the step is subdivided into 64 parts with position and velocity enclosures using the acceleration tube. The derivative sign is fixed on each cluster admitting zero and the surrounding signs are opposite. There are four events per half and eight per relative cycle. The shape coordinate $\zeta=(q_2-q_3)/(2q_1-q_2-q_3)$ crosses the real axis in $(-1,1)$, away from zero. The positive ray has four crossings of the same orientation. The eight cyclic gaps $g_i$ in phase obey

$$
\min_{k=1,\ldots,7}\max_i |g_i-g_{i+k}|>0.0319,\qquad
\min_{k=0,\ldots,7}\max_i |g_i-g_{k-i}|>0.0259 .
$$

Any shorter period up to rotation or permutation would shift the gap list nontrivially. Time reversal combined with an orthogonal transformation, phase shift and permutation would reflect it. Neither is possible. Since 18 and 115 are coprime and a labeled nonzero position must return, the first inertial period is $115T$.

**Spectrum.** Let $M=S(DF_-)^{-1}S DF_+$ be the linearized relative return. Inverse flow factors use symplectic transposition. Vertical motion has a separate block $M_z$ given by $\ddot z_i=\sum_{j\ne i}(z_j-z_i)/\|q_j-q_i\|^3$. For the planar traces, interpolate all factors simultaneously from their point midpoints. A varying factor $A$ in $M=LAP$ contributes $\operatorname{tr}(PL\,dA)$ and $2\operatorname{tr}(PML\,dA)$ to the differentials of the traces of $M$ and $M^2$. The full interpolation segment lies in the factor enclosures.

Planar center of mass motion contributes two rotating pairs. Time translation and rotation give two independent fixed directions spanning an isotropic subspace. Independence follows from the changing shape. Symplectic duality supplies two more unit multipliers counted algebraically. In the vertical block remove the center of mass and the two tilt directions. For the remaining sums of reciprocal pairs use

$$
s=\operatorname{tr}M-4\cos\theta-4,\quad q=\operatorname{tr}M^2-4\cos(2\theta),
\quad x,y=\tfrac12(s\pm\sqrt{2q-s^2}),\quad z=\operatorname{tr}M_z-2-2\cos\theta.
$$

The inertial matrices are the 115th powers because rotations commute with the flow. For each reciprocal sum $t$ evaluate $2\cos(115\arccos(t/2))$ at the interval midpoint using exact rational polynomial recurrence. Multiply its input radius by $115/\sqrt{1-\max|t|^2/4}$ for an error bound. The intervals for the sums over the full period are contained in $[-1.994,-1.967]$, $[-1.348,-1.347]$ and $[1.772,1.773]$. These are disjoint and strictly inside $(-2,2)$. This is a linear spectral conclusion only.

## 9. Arithmetic model and scope

The main calculation uses polynomial models in a real variable of modulus at most one. A scalar model is a polynomial plus an absolute remainder. Magnitude is bounded by the coefficient 1-norm plus remainder. Degrees are 14 for the trajectory and 10 for local derivatives. For multiplication, include the sum of absolute values of all omitted monomials, both interactions with the remainders and the product of remainders. For inversion, a computed polynomial $y$ is certified with $\|1-xy\|/\inf |x|$. For square roots, with $x>0$ and positive polynomial $y$, use $\|x-y^2\|/\inf|y|$. The latter polynomials start at a positive constant whose magnitude exceeds the tail. No accuracy assumption on the initial reciprocal or square-root guess is needed. A split scalar uses the usual product modulo $\epsilon^2=\sigma$. The real part of its positive square root is $\sqrt{(c+\sqrt{c^2-\sigma d^2})/2}$ and its odd part is $d$ divided by twice that real part. Boundary trigonometry uses degree 30 for $|x|\le1.1$, with an additional $10^{-31}$.

In ball.hpp the nominal coefficients for the flow are sums of two binary64 numbers. The local matrix models use binary64. The calculation assumes IEC 60559 round-to-nearest, gradual underflow, correct basic operations and explicit fused multiply-add, with no reassociation. Let $u=2^{-53}$. TwoSum gives the rounded high sum and exact residual. In a double-double sum the two low terms and high residual are added by two rounded operations before renormalization. In a product the high-product residual uses fma, the two cross products are included and the low-low product is covered by the error allowance. Each normalized low component has magnitude at most about $u$ times the high magnitude. These formulas incur at most $32u^2$ times the sum of the high magnitudes for addition, or their product for multiplication, away from underflow. The budget is $4\cdot10^{-30}$ per operation and $3\cdot10^{-16}$ in binary64. A convolution has at most degree plus one terms in any output coefficient and uses degree plus three such allowances. Scaling and addition account for their own errors.

Positive scalar bounds use a multiplicative margin of $1+10^{-11}$ and an absolute $10^{-265}$ floor, or a factor of $1-10^{-11}$ on positive lower bounds. The padding covers summation and rounding of the short nonnegative products and sums, the low components omitted from magnitude estimates and underflow at binary64 scales. Divisors must be separated from zero. Signed subtractions used to form positive margins first bound the subtracted quantity from above. Programs stop on failed inclusions or invalid bounds. Use the specified compilation flags. This is a custom arithmetic kernel, which makes the rounding assumptions and their implementation a priority for independent review. There is no formal verification of the compiler, the code, or its arithmetic.
