# The two-horizon current identity

Use the canonical ingoing model with \(M=\hbar=1\). Put \(q=Q^2,\ d=\sqrt{1-q},\ p=1+d,\ m=1-d,\ \Delta=(r-p)(r-m),\ f=\Delta/r^2\). Use \(x'=1/f\) with real logs of absolute values on each real interval and the same additive constant. Set
\[
 L=\ell(\ell+1),\quad U=L/r^2-b/r^3+H/r^4,\quad
 (f\psi')'+(\omega^2/f-U)\psi=0 .
\]
Channel 1 has \(b=3-\sqrt{9+4q(L-2)}\) from \(\ell=1\), channel 2 has the plus sign from 2. Both have \(H=4q\). Channel 0, the scalar from 0, uses \(b=-2,H=-2q\). Write \(X=x_0\omega=\pi p^2\omega/d,\ Z=z_0\omega=\pi m^2\omega/d\). All scattering statements below take real \(\omega>0\).

The exterior up solution is \(e^{i\omega x}+R e^{-i\omega x}\) at \(p\) and \(T e^{i\omega x}\) at positive infinity. The interior solution starts with \(e^{-i\omega x}\) and ends with \(A e^{i\omega x}+B e^{-i\omega x}\) at \(m\). Flux conservation gives \(t=|T|^2=1-|R|^2,\ |B|^2=1+|A|^2\). These solutions exist by the plane-wave Volterra equations at integrable ends. The outgoing Jost solution has nonzero incident coefficient by its positive current. The quantity integrated for one parity is
\[
 \frac{2\ell+1}{8\pi^2m^2}\,\omega(N-n_-),\quad
 N=\frac{|RB+e^X\bar A|^2}{e^{2X}-1},\qquad n_-=(e^{2Z}-1)^{-1}.
\]

Here \(v=t_{\rm time}+x\) on the right future inner horizon. For each canonical real oscillator use \(e^{-i\omega v}/\sqrt{4\pi\omega}\). Two frequency contractions and the sphere average \((2\ell+1)/(4\pi m^2)\) give the prefactor above. The assumed Unruh up and partner pair has diagonal occupation \(n_+=(e^{2X}-1)^{-1}\) and cross covariance \(\sqrt{n_+(1+n_+)}\). The partner enters as a creator. The in modes from infinity are empty. Expansion yields
\[
 N=n_+|RB|^2+(1+n_+)|A|^2+2\sqrt{n_+(1+n_+)}\Re(RAB).
\]
The inner affine comparison removes \(n_-\). In a Hartle–Hawking bath one adds \(t n_+ |B|^2\) to \(N\). The sign brackets concern the Unruh choice only. See [Zilberman, Levi and Ori, Eqs. 9–13](https://arxiv.org/pdf/1906.11303#page=3) for the massless scalar convention.

## Continuation past zero

For the scalar, \(\psi/r\) satisfies a regular equation there. For either axial channel multiply the equation by \(r^4\) and expand \(\psi=\sum_{k\ge-1}a_k r^k\). The indicial polynomial is \(q(k+1)(k-4)\). Through \(k=4\) the other terms are
\[
 [b-2(k-1)(k-3)]a_{k-1}+[(k-2)(k-3)-L]a_{k-2}.
\]
The frequency term starts six indices back. With \(a_{-1}=1\), \(4qa_0=b-6\). The identity \(b(b-6)=4q(L-2)\) gives \(a_1=0,\ 6qa_2=-La_0,\ 4qa_3=ba_2\). The resonance obstruction \((b-6)a_3+(2-L)a_2\) vanishes. Frobenius theory thus gives meromorphic solutions without logarithms. The real current \(\Im(\bar\psi\psi_x)/\omega\) takes the same constant value on the two sides of zero, by continuation of its Laurent expansion on the real axis.

## The upper half-plane

The outgoing solution continues to negative infinity with only the outgoing exponential in the continued coordinate. Here is a justification of the boundary assertion. Strip \(e^{i\omega x}\) and solve from infinity using the Volterra kernel \((e^{2i\omega(x'-x)}-1)/(2i\omega)\) against \(U(r')\,dr'\), up to the orientation sign. For large \(|r|\) in the closed upper half-plane integrate vertically upwards. The imaginary part of \(x\) increases since \(1/f=1+O(1/r)\). The integrated absolute potential is \(O(1/|r|)\) uniformly, by comparison with \(\int_0^\infty (|r|^2+s^2)^{-1}ds\). The Neumann series converges locally uniformly, defines a holomorphic solution and gives stripped data \(1+O(1/|r|),\ O(1/|r|)\) for value and \(x\)-derivative. One can differentiate using path deformation between adjacent rays, whose connecting segments at infinity vanish. On the positive real boundary these data identify the outgoing Jost solution by uniqueness. Continue in the simply connected upper half-plane. Both logs acquire \(+i\pi\) at negative infinity. The resulting current on \(r<m\) is \(t e^{Z-X}\).

Across \(p\), the two terms of the up solution acquire factors \(e^{-X/2},e^{X/2}\), respectively. Across \(m\) positive and negative exponentials acquire \(e^{Z/2},e^{-Z/2}\). Thus writing \(s=e^X,\ u=e^Z,\ a=|A|^2,\ r_0=|R|^2,\ c=\Re(RAB)\), the current multiplied by \(su\) is
\[
 u^2(1+a)+u^2s^2r_0a+2su^2c-s^2r_0(1+a)-a-2sc=u^2(1-r_0).
\]
Eliminating \(c\) gives the central identity
\[
 \boxed{N-n_-=t(|A|^2-n_-)} .
\]
The Lean lemmas current_identity and factorization check this elimination. It uses both the real-axis scattering convention and the meromorphic extension at zero.

For the counterclockwise circuit around both horizons write \(\tau\) for the trace of the physical transfer. The event monodromy is diagonal with entries \(e^X,e^{-X}\) in incoming, outgoing order. The inner one has entries \(e^{-Z},e^Z\) in its own basis. The basis change has columns \((B,A),(\bar A,\bar B)\). Multiplication gives
\[
 \tau=2\cosh(X-Z)-4\sinh X\sinh Z\,a,\qquad
 a-n_-=\frac{2e^{-X}\cosh Z-\tau}{4\sinh X\sinh Z}.
\]
The connecting path can run along the interval between the horizons. Enclosing zero adds the identity. This trace is independent of phase origins.

## Parity

For \(\mu=L-2\), use \(W=c+b\Delta/[r^3(\mu r+b)],\ c=\mu L/(2b)\). Substitution gives \(fU=W^2-W_x-c^2\) using the quadratic for \(b\). Intertwining with \(\partial_x+W\) gives the partner \(W^2+W_x-c^2\). At the dipole take \(b/\mu\to-2q/3,\ c\to-3/(2q)\) in the rational expression. At infinity and the event horizon \(W\to c\). At the inner horizon \(W\to c_i=c\) except when the negative branch pole coincides with \(m\), i.e. \((L+2)d=L\). There, cancelling \(r-m\) first gives \(c_i=-c\). This exception is outside the brackets. The reflection \(R\) gains \((c-i\omega)/(c+i\omega)\), while \(A,B\) gain \((c_i+i\omega)/(c-i\omega),(c_i-i\omega)/(c-i\omega)\), respectively. Thus \(|A|,|B|,|R|\) and \(RAB\) agree in both parities, including at coincidence. Where there is a pole we use this meromorphic partner, with no free boundary condition there. Both parities have identical densities. The coupled flux sums both channels with a factor of two. The scalar uses one copy.

See [the bounds](TAIL_AND_QUADRATURE_BOUNDS.md) for all integration estimates, [the endpoint proof](NEAR_EXTREMAL_LAW.md) for the asymptotic and [the verification record](BREAKER.md) for the formal boundary.
