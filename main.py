
import numpy as np
import matplotlib.pyplot as plt

RNG = np.random.default_rng(7)
MAS = np.pi / (180 * 3600 * 1000)       # milliarcsecond in radians
WAVELENGTH = 600e-9                     # m
N_PHOTONS = 4000                        # per baseline per time sample
L_ATT = 100.0                           # m, illustrative 1/e loss length of optical link
ENT_VIS = 0.90                          # visibility factor of the shared entanglement
EPSILON = 0.01                          # astronomical photons per temporal mode


# ---------- 1. Exact two-photon model of the GJC measurement ----------
def gjc_probabilities(g, delta):
    """Return (P_correlated, P_anticorrelated) for one photon at each station.
    Output modes: A+, A-, B+, B-."""
    rho = 0.5 * np.array([[1, np.conj(g)], [g, 1]])   # astronomical photon (A, B)
    weights, states = np.linalg.eigh(rho)
    d = np.array([1, np.exp(1j * delta)]) / np.sqrt(2)  # ancilla photon (A, B)
    split = np.array([1, -1, 1, -1]) / np.sqrt(2)          # ancilla port signs
    beta = np.array([d[0], d[0], d[1], d[1]]) * split
    corr = anti = 0.0
    for w, c in zip(weights, states.T):
        alpha = np.array([c[0], c[0], c[1], c[1]]) / np.sqrt(2)
        for i in (0, 1):
            for j in (2, 3):
                p = w * abs(alpha[i] * beta[j] + alpha[j] * beta[i]) ** 2
                if i == j - 2:
                    corr += p
                else:
                    anti += p
    return corr, anti


# ---------- 2. Sky model and array ----------
def make_sky(n=96, fov=8.0):
    """Unequal binary star plus a faint ring. fov in mas."""
    x = (np.arange(n) - n // 2) * fov / n
    L, M = np.meshgrid(x, x)
    spot = lambda x0, y0, s: np.exp(-((L - x0) ** 2 + (M - y0) ** 2) / (2 * s ** 2))
    sky = spot(-0.9, -0.3, 0.15) + 0.6 * spot(1.0, 0.6, 0.15)
    sky += 0.04 * np.exp(-((np.hypot(L, M) - 2.5) / 0.2) ** 2)
    return sky / sky.sum(), L, M


def uv_coverage(n_tel=6, radius=120.0, n_times=15):
    """Baselines rotated through 12 h (source near the celestial pole)."""
    pos = RNG.uniform(-radius, radius, (n_tel, 2))
    base = np.array([pos[j] - pos[i] for i in range(n_tel) for j in range(i + 1, n_tel)])
    uv = []
    for h in np.linspace(0, np.pi, n_times, endpoint=False):
        R = np.array([[np.cos(h), -np.sin(h)], [np.sin(h), np.cos(h)]])
        uv.append(base @ R.T)
    return np.vstack(uv)                                # metres


def fourier_matrix(uv, L, M):
    k = 2 * np.pi * MAS / WAVELENGTH
    return np.exp(-1j * k * (np.outer(uv[:, 0], L.ravel()) + np.outer(uv[:, 1], M.ravel())))


# ---------- 3. Noisy measurements ----------
def fringe(n, p_plus):
    """Estimate 2p-1 from n binomial trials."""
    return 2 * RNG.binomial(n, np.clip(p_plus, 0, 1)) / np.maximum(n, 1) - 1


def measure(g, baseline, scheme):
    """Return (estimated visibility, inverse-variance weight)."""
    size = g.shape
    if scheme == "heterodyne":
        sigma = np.sqrt(2 / (EPSILON * N_PHOTONS))      # weak-source limit
        noise = RNG.normal(0, sigma, size) + 1j * RNG.normal(0, sigma, size)
        return g + noise, np.full(size, 1 / sigma ** 2)
    if scheme == "direct":
        eta, v = np.exp(-baseline / L_ATT), 1.0
    else:                                               # quantum (GJC): 50% success
        eta, v = np.full(size, 0.5), ENT_VIS
    n = RNG.binomial(N_PHOTONS // 2, eta)               # per phase setting
    re = fringe(n, (1 + v * g.real) / 2)                # delta = 0
    im = fringe(n, (1 + v * g.imag) / 2)                # delta = pi/2
    est = np.where(n > 0, (re + 1j * im) / v, 0)
    return est, n * v ** 2


# ---------- 4. CLEAN image reconstruction ----------
def clean(vis, weight, F, shape, gain=0.1, n_iter=400):
    w = weight / weight.sum()
    dirty = (F.conj().T @ (w * vis)).real
    model, res = np.zeros_like(dirty), dirty.copy()
    for _ in range(n_iter):
        k = np.argmax(res)
        if res[k] <= 0:
            break
        flux = gain * res[k]
        model[k] += flux
        res -= flux * (F.conj().T @ (w * F[:, k])).real  # subtract point-spread function
    return model.reshape(shape)


def blur(img, sigma_px=2.0):
    fy, fx = np.meshgrid(*map(np.fft.fftfreq, img.shape), indexing="ij")
    H = np.exp(-2 * (np.pi * sigma_px) ** 2 * (fx ** 2 + fy ** 2))
    return np.fft.ifft2(np.fft.fft2(img) * H).real


def main():
    # check the simulation shortcut against the exact two-photon calculation
    g_test, delta = 0.7 * np.exp(0.8j), 0.3
    corr, anti = gjc_probabilities(g_test, delta)
    assert np.isclose(corr + anti, 0.5)
    assert np.isclose((corr - anti) / (corr + anti), (g_test * np.exp(-1j * delta)).real)
    print("GJC two-photon check passed (success probability = 0.5)")

    sky, L, M = make_sky()
    uv = uv_coverage()
    F = fourier_matrix(uv, L, M)
    g_true = F @ sky.ravel()
    baseline = np.linalg.norm(uv, axis=1)
    print(f"Longest baseline {baseline.max():.0f} m -> resolution "
          f"{WAVELENGTH / baseline.max() / MAS:.2f} mas")

    target = blur(sky)
    fig, ax = plt.subplots(2, 3, figsize=(13, 8))
    ax[0, 0].imshow(target, origin="lower", cmap="inferno")
    ax[0, 0].set_title("True sky")
    ax[0, 1].plot(*np.vstack([uv, -uv]).T, ".", ms=2)
    ax[0, 1].set_title("uv coverage (m)")
    ax[0, 1].set_aspect("equal")

    for a, scheme in zip(ax[1], ["direct", "quantum", "heterodyne"]):
        est, wt = measure(g_true, baseline, scheme)
        img = blur(clean(est, wt, F, sky.shape))
        rmse = np.sqrt(np.mean(np.abs(est - g_true) ** 2))
        cc = np.corrcoef(img.ravel(), target.ravel())[0, 1]
        print(f"{scheme:11s} visibility RMSE {rmse:.3f}   image correlation {cc:.3f}")
        a.imshow(img, origin="lower", cmap="inferno")
        a.set_title(f"{scheme} (corr {cc:.2f})")

    # noise vs baseline: where the quantum scheme wins
    B = np.linspace(10, 800, 200)
    ax[0, 2].semilogy(B, np.sqrt(4 / (N_PHOTONS * np.exp(-B / L_ATT))), label="direct")
    ax[0, 2].semilogy(B, np.full_like(B, np.sqrt(4 / (N_PHOTONS * 0.5)) / ENT_VIS), label="quantum")
    ax[0, 2].semilogy(B, np.full_like(B, np.sqrt(4 / (N_PHOTONS * EPSILON))), label="heterodyne")
    ax[0, 2].set(title="Approx. visibility noise", xlabel="baseline (m)")
    ax[0, 2].legend()

    plt.tight_layout()
    plt.savefig("interferometry_results.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
