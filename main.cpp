#include <iostream>
#include <iomanip>
#include <complex>
#include <array>
#include <cmath>
#include <functional>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#endif

using dcomp = std::complex<double>;
using State = std::array<dcomp, 2>;

struct NeutrinoParams {
    double deltaM2;
    double theta;
    double E;
    std::function<double(double)> n_e;
};

struct BinaryParams {
    double M1_sun    = 0.584;
    double M2_sun    = 1.397;
    double R1_sun    = 0.590;
    double P_orb_day = 0.68652;
    double beta      = 0.8;          // CAK β (0.5–1.0 typical)
    double v_inf_kms = 400.0;        // terminal velocity
    double K_MB      = 1.5e-9;       // tuned so ζ↑ closer to paper
    double alpha_AM  = 1.0;
    double beta_MT   = 0.9;
};

constexpr double G         = 6.67430e-8;
constexpr double MSUN      = 1.989e33;
constexpr double RSUN      = 6.960e10;
constexpr double MP        = 1.6726219e-24;
constexpr double DAY_TO_S  = 86400.0;
constexpr double V_FACTOR  = 7.63e-14;  // V [eV] = 7.63e-14 * n_e [cm⁻³]

inline State operator+(const State& a, const State& b) {
    return {a[0] + b[0], a[1] + b[1]};
}

inline State operator*(const State& s, double scalar) {
    return {s[0] * scalar, s[1] * scalar};
}

double eggleton_C(double q) {
    if (q <= 0.0) return 0.0;
    double q13 = std::pow(q, 1.0/3.0);
    double q23 = q13 * q13;
    double denom = 0.6 * q23 + std::log(1.0 + q13);
    double f = 0.49 * q23 / denom;
    double term1 = (2.0/3.0) * 0.49 * std::pow(q, -1.0/3.0) * denom;
    double term2 = -0.49 * q23 * (0.4 * std::pow(q, -1.0/3.0) +
                                  (1.0/3.0) * std::pow(q, -2.0/3.0) / (1.0 + q13));
    double df_dq = (term1 + term2) / (denom * denom);
    return (1.0 + q) * (q / f) * df_dq;
}

double compute_zeta_up(const BinaryParams& bp) {
    double q = bp.M1_sun / bp.M2_sun;
    double zeta_L_cons = -2.0 * (1.0 - q) + eggleton_C(q);

    // Improved zeta_MB (depends on R^4 Ω^3)
    double Omega = 2.0 * M_PI / (bp.P_orb_day * DAY_TO_S);
    double zeta_MB = -1.2e-2 * bp.K_MB * std::pow(bp.R1_sun, 4) * std::pow(Omega, 3);

    double zeta_Tidal = 0.012;  // fixed from paper example
    double mu = bp.M1_sun * bp.M2_sun / std::pow(bp.M1_sun + bp.M2_sun, 2.0);
    double zeta_NCMT = (1.0 - bp.beta_MT) * (bp.alpha_AM - 1.0) / (mu * q);

    return zeta_L_cons + zeta_MB + zeta_Tidal + zeta_NCMT;
}

double n_e_wind(double r_cm, const BinaryParams& bp) {
    double r_star = bp.R1_sun * RSUN;
    if (r_cm < r_star * 1.2) return 1e6;

    double escape_frac = 1.0 - r_star / r_cm;
    escape_frac = std::max(escape_frac, 5e-3);
    double v = (bp.v_inf_kms * 1e5) * std::pow(escape_frac, bp.beta);

    double Mdot_base = 1e-15 * MSUN / (3.15576e7);
    double zeta = compute_zeta_up(bp);
    double scale = 1.0 + 0.3 * std::max(-1.0, zeta / -0.3);
    double Mdot = Mdot_base * std::max(0.05, scale);

    double rho = Mdot / (4.0 * M_PI * r_cm * r_cm * v);
    constexpr double mu_e = 0.6;
    double ne = rho / (mu_e * MP);
    return std::min(ne, 1e10);
}

using Matrix2x2 = std::array<std::array<dcomp, 2>, 2>;

Matrix2x2 compute_H(double x, const NeutrinoParams& p) {
    double delta = p.deltaM2 / (4.0 * p.E * 1e9);
    double V = V_FACTOR * p.n_e(x);
    double c2t = std::cos(2.0 * p.theta);
    double s2t = std::sin(2.0 * p.theta);
    Matrix2x2 H{};
    H[0][0] = dcomp(-delta * c2t + V, 0.0);
    H[0][1] = dcomp(delta * s2t, 0.0);
    H[1][0] = dcomp(delta * s2t, 0.0);
    H[1][1] = dcomp(delta * c2t, 0.0);
    return H;
}

State apply_H(const Matrix2x2& H, const State& psi) {
    return {H[0][0] * psi[0] + H[0][1] * psi[1],
            H[1][0] * psi[0] + H[1][1] * psi[1]};
}

State deriv(double x, const State& psi, const NeutrinoParams& p) {
    auto H = compute_H(x, p);
    State tmp = apply_H(H, psi);
    dcomp minus_i(0.0, -1.0);
    return {minus_i * tmp[0], minus_i * tmp[1]};
}

void rk4_step(State& y, double x, double h,
              const std::function<State(double, const State&, const NeutrinoParams&)>& f,
              const NeutrinoParams& p) {
    State k1 = f(x, y, p);
    State k2 = f(x + h/2, y + k1*(h/2), p);
    State k3 = f(x + h/2, y + k2*(h/2), p);
    State k4 = f(x + h,   y + k3*h,     p);
    for (int i = 0; i < 2; ++i) {
        y[i] += (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]) * (h / 6.0);
    }
}

int main() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif

    BinaryParams bp;

    NeutrinoParams base_p{};
    base_p.deltaM2 = 2.5e-3;
    base_p.theta   = 0.785398;
    base_p.E       = 0.5;

    double baseline = 1.5e13;  // ~215 R_sun — full wind envelope
    double h = baseline / 500000.0;

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "Impact (R_donor)\tP_ee\tP_emu\tUnitarity\tζ↑\tM\tStatus\n";

    std::vector<double> b_factors = {50, 100, 150, 200, 250, 300};

    for (double impact_b_factor : b_factors) {
        NeutrinoParams p = base_p;
        p.n_e = [&bp, impact_b_factor](double x) -> double {
            double b = impact_b_factor * bp.R1_sun * RSUN;
            double r = std::sqrt(x * x + b * b);
            return n_e_wind(r, bp);
        };

        State psi = {1.0, 0.0};
        double x = 0.0;
        double max_norm = 1.0;
        bool stable = true;

        while (x < baseline) {
            double step = std::min(h, baseline - x);
            rk4_step(psi, x, step, deriv, p);
            x += step;

            double norm = std::norm(psi[0]) + std::norm(psi[1]);
            if (norm > max_norm) max_norm = norm;

            if (std::isnan(norm) || std::isinf(norm)) {
                stable = false;
                break;
            }
        }

        double pee = std::norm(psi[0]);
        double pemu = std::norm(psi[1]);

        double zeta = compute_zeta_up(bp);
        double zeta_ad = -0.331;
        double M = zeta / zeta_ad;
        std::string status = (M < 1.0) ? "Stable" : "Unstable";

        std::cout << impact_b_factor << "\t"
                  << pee << "\t"
                  << pemu << "\t"
                  << max_norm << "\t"
                  << zeta << "\t"
                  << M << "\t"
                  << status << "\n";
    }

    return 0;
}
