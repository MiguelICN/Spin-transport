"""Make the three control-preparation figures from the archived N=10 run.

The reduced observables come from compare.m's CSVs. Reconstruct the early
conditional bulk states for the magnetization panels and check their overlaps
against the same CSVs before plotting.
"""

import csv
import re
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent
DATA = HERE / "N10_results"
N = 10
J = 1.0
DELTA = 0.5
G = 0.1
PHI = np.pi / 3
EARLY_END = 40.0
BRANCHES = ("00", "01", "10", "11")
PAIRS = [(a, b) for a in range(4) for b in range(a + 1, 4)]


def control_kets():
    """Use the same Park–Miller sequence and spinor convention as compare.m."""
    seed = 271828

    def uniform():
        nonlocal seed
        seed = (16807 * seed) % 2147483647
        return seed / 2147483647

    random_product = np.array([1.0 + 0j])
    for _ in range(N):
        u = uniform()
        phi = 2 * np.pi * uniform()
        random_product = np.kron(
            random_product, [np.sqrt(u), np.exp(1j * phi) * np.sqrt(1 - u)]
        )
    polarized = np.zeros(2**N)
    polarized[0] = 1
    neel = np.zeros(2**N)
    neel[int("01" * (N // 2), 2)] = 1
    source = (HERE.parent / "xxz_helix_states" / "XXZ_Phantom_edge_dynamics.m").read_text()
    block = source.split('10-><|"Phi"->', 1)[1]
    ket_text = block.split('"UploadedPhantom"->{', 1)[1].split("}", 1)[0]
    helix = np.array([
        complex(*map(float, re.findall(r"\(([^)]+)\)", entry.replace("*^", "e"))))
        for entry in ket_text.split(",")
    ])
    helix /= np.linalg.norm(helix)
    return {"Helix": helix, "RandomProduct": random_product, "PolarizedZ": polarized, "NeelZ": neel}


def conditional_spectra():
    basis = np.arange(2**N)
    masks = 1 << np.arange(N - 1, -1, -1)
    sigma_z = 1.0 - 2.0 * ((basis[:, None] & masks) != 0)
    bulk = np.diag(J * DELTA / 4 * np.sum(sigma_z[:, :-1] * sigma_z[:, 1:], axis=1))
    bulk = bulk.astype(complex)
    for j in range(N - 1):
        flips = basis[sigma_z[:, j] != sigma_z[:, j + 1]]
        bulk[flips ^ (masks[j] | masks[j + 1]), flips] += J / 2
    bulk[basis ^ masks[0], basis] += J / 4
    bulk[basis ^ masks[-1], basis] += (J / 4) * np.exp(1j * PHI * sigma_z[:, -1])

    spectra = []
    for edge in BRANCHES:
        a, b = (1 - 2 * int(bit) for bit in edge)
        fields = (G / 4) * (a * sigma_z[:, 0] + b * sigma_z[:, -1])
        spectra.append(np.linalg.eigh(bulk + np.diag(fields)))
    return spectra, sigma_z


def load_run(name):
    columns = ["Time", "BulkReturn", "FullReturn", "MinPPT", "Rate1Active"]
    columns += [
        f"{component}Gamma_{BRANCHES[a]}_{BRANCHES[b]}"
        for component in ("Re", "Im")
        for a, b in PAIRS
    ]
    # Mathematica CSV may quote numeric columns that contain empty fields.
    with (DATA / f"{name}.csv").open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle)
        data = np.array([[float(row[key]) for key in columns] for row in rows])
    np.testing.assert_allclose(data[:, 0], np.arange(50001) / 100, atol=1e-12, rtol=0)
    order = np.loadtxt(
        DATA / f"{name}_helix_order.csv", delimiter=",", skiprows=1, usecols=(0, 3)
    )
    overlaps = data[:, 5:11] + 1j * data[:, 11:17]
    return data[:, :5], overlaps, order


def early_magnetization(ket, times, spectra, sigma_z, expected_overlaps, expected_return):
    weights = [vectors.conj().T @ ket for _, vectors in spectra]
    magnetization = []
    for indices in np.array_split(np.arange(len(times)), 16):
        batch = times[indices]
        branches = np.stack(
            [
                (np.exp(-1j * batch[:, None] * energies) * weight) @ vectors.T
                for (energies, vectors), weight in zip(spectra, weights)
            ],
            axis=1,
        )
        gamma = branches @ branches.conj().transpose(0, 2, 1)
        a, b = np.array(PAIRS).T
        np.testing.assert_allclose(
            gamma[:, a, b], expected_overlaps[indices], atol=2e-10, rtol=0
        )
        returns = np.mean(np.abs(branches @ ket.conj()) ** 2, axis=1)
        np.testing.assert_allclose(returns, expected_return[indices], atol=2e-10, rtol=0)
        # With |++> probes, tracing out AB gives the equal mixture of the branches.
        magnetization.append((np.abs(branches) ** 2).mean(axis=1) @ sigma_z)
    return np.concatenate(magnetization)


def plot(name, data, overlaps, order, magnetization):
    t, bulk_return, full_return, min_pt, min_rate = data.T
    early = t <= EARLY_END
    plt.rcParams.update(
        {
            "font.size": 12,
            "axes.titlesize": 14,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(13.8, 6.15), layout="constrained")
    magnet, returns, helical = axes[0]
    schur, ppt, rates = axes[1]
    for ax in axes.ravel():
        ax.set_xlabel(r"$Jt$")
        ax.tick_params(length=3)
        if ax is not magnet:
            ax.grid(axis="y", alpha=0.2)

    spacing = EARLY_END / (len(magnetization) - 1)
    image = magnet.imshow(
        magnetization.T,
        extent=(-spacing / 2, EARLY_END + spacing / 2, 0.5, N + 0.5),
        origin="lower",
        aspect="auto",
        cmap="RdBu_r",
        vmin=-1,
        vmax=1,
        interpolation="nearest",
        rasterized=True,
    )
    magnet.set(
        title=r"Bulk magnetization $2\langle S_j^z\rangle$",
        ylabel="Site $j$",
        xlim=(0, EARLY_END),
    )
    magnet.set_yticks([1, 3, 5, 7, 10])
    fig.colorbar(image, ax=magnet, ticks=[-1, 0, 1], pad=0.025)
    returns.set(title="Return to initial state", xlim=(0, EARLY_END), ylim=(-0.02, 1.05))
    returns.plot(t[early], bulk_return[early], label=r"$F_E$", color="#005b85")
    returns.plot(
        t[early], full_return[early], label=r"$F_{ABE}$", ls="--", color="#b05f14"
    )
    returns.legend(frameon=False, loc="upper right", ncols=2)

    helical.set(
        title=r"Projected helical order $|m_{\mathrm{hel}}|$",
        xlim=(0, 500),
        ylim=(0, 1.05),
    )
    helical.plot(order[:, 0], order[:, 1], color="#176851", lw=1.05)

    schur.set(title=r"Schur overlaps $|\Gamma_{ab}|$", xlim=(0, 500), ylim=(-0.02, 1.05))
    for (a, b), values in zip(PAIRS, np.abs(overlaps).T):
        schur.plot(t, values, label=f"{BRANCHES[a]},{BRANCHES[b]}", lw=0.95)
    schur.legend(frameon=True, framealpha=0.9, ncols=2, fontsize=9, loc="upper right")
    ppt.set(
        title=r"Partial transpose $\lambda_{\min}$",
        xlim=(0, 500),
        ylim=(-0.065, 0.127),
    )
    ppt.axhline(0, color="0.35", ls="--", lw=0.9)
    ppt.plot(t, min_pt, color="#005b85", lw=1)
    rates.set(title=r"Smallest canonical rate $\gamma_1/J$", xlim=(0, 500))
    rates.axhline(0, color="0.35", ls="--", lw=0.9)
    rates.plot(t, np.minimum(min_rate, 0), color="#713e88", lw=1)

    fig.savefig(HERE / f"{name}_dynamics.pdf", dpi=220)
    plt.close(fig)


def main():
    spectra, sigma_z = conditional_spectra()
    for name, ket in control_kets().items():
        data, overlaps, order = load_run(name)
        early = (data[:, 0] <= EARLY_END) & (np.arange(len(data)) % 5 == 0)
        magnetization = early_magnetization(
            ket, data[early, 0], spectra, sigma_z, overlaps[early], data[early, 1]
        )
        plot(name, data, overlaps, order, magnetization)
        print(f"{name}: verified {len(magnetization)} magnetization samples")


if __name__ == "__main__":
    main()
