"""Exact symbolic checks for the central-oddness symmetry and fourth-power
cancellation in Sections 4.3 and 6.1 of PROOF.md (PC-90403).

Verifies with exact SymPy rational/symbolic algebra:
1. Central equivariance K^+(-X, -Y) = -K^+(X, Y) of the disk Biot-Savart kernel (1).
2. First variation of K^+(X, R_j Y) + K^+(X, -R_j Y) with respect to source displacements:
   - Non-odd displacement (U_- = +U) yields a nonzero O(R_j) first-moment term
     (order b_j R_j^3 after physical area scaling R_j^2) in both direct and wall parts.
   - Centrally odd displacement U(-y) = -U(y) (U_- = -U) cancels the O(R_j) term
     identically in both direct and wall parts, leaving O(R_j^2) (order b_j R_j^4
     after physical area scaling) matching the diagonal coefficients in (23).
3. Inner-layer origin cancellation: for target X = R_i Y_i (R_i << R_j), a centrally
   odd source displacement cancels delta_Y K^+(0, Y)[U] + delta_Y K^+(0, -Y)[-U] = 0
   identically at X = 0 in both direct and wall parts, so dividing by R_i leaves O(1).
4. Second-variation equivariance and passive-Jacobian evenness D_V(-X) = D_V(X).
"""
import sympy as sp


def K_plus(W_X, Z_Y, W_Y):
    """Disk velocity kernel K^+(X, Y) from eq. (1) without the i/(2*pi) prefactor."""
    return 1 / (W_X - W_Y) + Z_Y / (1 - W_X * Z_Y)


def main():
    W_X, Z_Y, W_Y = sp.symbols("W_X Z_Y W_Y")
    dZ, dW = sp.symbols("dZ dW")
    R_j, R_i = sp.symbols("R_j R_i", positive=True)
    eps = sp.symbols("eps")

    # 1. Equivariance K^+(-X, -Y) = -K^+(X, Y)
    equiv = sp.simplify(K_plus(-W_X, -Z_Y, -W_Y) + K_plus(W_X, Z_Y, W_Y))
    assert equiv == 0, f"Equivariance failed: {equiv}"

    # 2. First variation of pair (R_j Y, -R_j Y) at outer point X
    def pair_first_variation(sign_minus):
        # Displacement at +Y is (dZ, dW); at -Y is sign_minus * (dZ, dW)
        f_plus = K_plus(W_X, R_j * (Z_Y + eps * dZ), R_j * (W_Y + eps * dW))
        f_minus = K_plus(
            W_X,
            R_j * (-Z_Y + eps * sign_minus * dZ),
            R_j * (-W_Y + eps * sign_minus * dW),
        )
        return sp.diff(f_plus + f_minus, eps).subs(eps, 0)

    # 2a. General / even displacement (U_- = +U): nonzero R_j^1 term (area-scaled R_j^3)
    var_even = pair_first_variation(+1)
    ser_even = sp.series(var_even, R_j, 0, 3).removeO()
    c1_even = sp.simplify(ser_even.coeff(R_j, 1))
    assert c1_even == sp.simplify(2 * dW / W_X**2 + 2 * dZ), f"Unexpected even c1: {c1_even}"
    assert c1_even != 0

    # 2b. Centrally odd displacement U(-y) = -U(y) (U_- = -U): R_j^1 term vanishes identically
    var_odd = pair_first_variation(-1)
    ser_odd = sp.series(var_odd, R_j, 0, 4).removeO()
    c1_odd = sp.simplify(ser_odd.coeff(R_j, 1))
    c2_odd = sp.simplify(ser_odd.coeff(R_j, 2))
    c3_odd = sp.simplify(ser_odd.coeff(R_j, 3))
    assert c1_odd == 0, f"Odd c1 should vanish, got: {c1_odd}"
    assert c2_odd == sp.simplify(4 * W_Y * dW / W_X**3 + 4 * W_X * Z_Y * dZ), (
        f"Unexpected odd c2: {c2_odd}"
    )
    assert c3_odd == 0, f"Odd c3 should vanish by parity, got: {c3_odd}"

    # 3. Inner-layer origin cancellation: target X = R_i * W_i acting under source pair at +/-Y
    W_i = sp.symbols("W_i")
    var_inner = (
        sp.diff(
            K_plus(R_i * W_i, Z_Y + eps * dZ, W_Y + eps * dW)
            + K_plus(R_i * W_i, -Z_Y - eps * dZ, -W_Y - eps * dW),
            eps,
        ).subs(eps, 0)
    )
    ser_inner = sp.series(var_inner, R_i, 0, 3).removeO()
    c0_inner = sp.simplify(ser_inner.coeff(R_i, 0))
    c1_inner = sp.simplify(ser_inner.coeff(R_i, 1))
    assert c0_inner == 0, f"Inner origin translation should vanish, got: {c0_inner}"
    assert c1_inner == sp.simplify(4 * W_i * dW / W_Y**3 + 4 * W_i * Z_Y * dZ), (
        f"Unexpected inner c1: {c1_inner}"
    )

    # 4. Passive spatial Jacobian evenness D_V(-X) = D_V(X)
    # Background velocity from pair (+/-Y) is odd in W_X, so its d/dW_X derivative is even.
    bg_vel = K_plus(W_X, Z_Y, W_Y) + K_plus(W_X, -Z_Y, -W_Y)
    assert sp.simplify(bg_vel.subs(W_X, -W_X) + bg_vel) == 0
    jac = sp.diff(bg_vel, W_X)
    assert sp.simplify(jac.subs(W_X, -W_X) - jac) == 0

    # 5. Second-variation equivariance: A''(Y0)[U1, U2] is odd when U1, U2 are odd
    dZ1, dW1, dZ2, dW2, t1, t2 = sp.symbols("dZ1 dW1 dZ2 dW2 t1 t2")
    dX1, dX2 = sp.symbols("dX1 dX2")

    def pair_field(w_x, z_y, w_y):
        return K_plus(w_x, z_y, w_y) + K_plus(w_x, -z_y, -w_y)

    expr_pos = pair_field(
        W_X + t1 * dX1 + t2 * dX2,
        Z_Y + t1 * dZ1 + t2 * dZ2,
        W_Y + t1 * dW1 + t2 * dW2,
    )
    expr_neg = pair_field(
        -W_X - t1 * dX1 - t2 * dX2,
        Z_Y + t1 * dZ1 + t2 * dZ2,
        W_Y + t1 * dW1 + t2 * dW2,
    )
    sec_pos = sp.diff(expr_pos, t1, t2).subs({t1: 0, t2: 0})
    sec_neg = sp.diff(expr_neg, t1, t2).subs({t1: 0, t2: 0})
    assert sp.simplify(sec_pos + sec_neg) == 0

    print("PASS: central-oddness equivariance, O(R_j^3) cancellation, inner-origin cancellation,")
    print("      passive Jacobian evenness, and second-variation oddness verified symbolically.")


if __name__ == "__main__":
    main()
