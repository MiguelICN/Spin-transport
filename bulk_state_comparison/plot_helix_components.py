"""Plot the helix bulk marginal's three local spin components for 0 <= Jt <= 40."""

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from plot_control_dynamics import (
    DATA,
    EARLY_END,
    HERE,
    N,
    PAIRS,
    conditional_spectra,
    control_kets,
    load_run,
)


def main():
    spectra, sigma_z = conditional_spectra()
    ket = control_kets()["Helix"]
    data, overlaps, _ = load_run("Helix")
    selection = (data[:, 0] <= EARLY_END) & (np.arange(len(data)) % 5 == 0)
    times = data[selection, 0]
    expected_overlaps = overlaps[selection]
    weights = [vectors.conj().T @ ket for _, vectors in spectra]
    components = np.empty((len(times), N, 3))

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
        components[indices, :, 2] = (np.abs(branches) ** 2).mean(axis=1) @ sigma_z
        for site in range(N):
            split = branches.reshape(len(batch), 4, 2**site, 2, 2 ** (N - site - 1))
            raising = np.einsum(
                "talr,talr->t", split[:, :, :, 0, :].conj(), split[:, :, :, 1, :]
            ) / 4
            components[indices, site, 0] = 2 * raising.real
            components[indices, site, 1] = 2 * raising.imag

    # Check both transverse sign conventions against the initial helix and the
    # independently recorded complex order parameter from Mathematica.
    angles = (np.arange(N) - 1) * np.pi / 3
    np.testing.assert_allclose(components[0, :, 0], -np.cos(angles), atol=2e-12)
    np.testing.assert_allclose(components[0, :, 1], -np.sin(angles), atol=2e-12)
    np.testing.assert_allclose(components[0, :, 2], 0, atol=2e-12)
    order = -np.mean(
        (components[:, :, 0] + 1j * components[:, :, 1]) * np.exp(-1j * angles), axis=1
    )
    reference = np.loadtxt(
        DATA / "Helix_helix_order.csv", delimiter=",", skiprows=1, usecols=(0, 1, 2)
    )
    reference = reference[reference[:, 0] <= EARLY_END]
    np.testing.assert_allclose(times[::5], reference[:, 0], atol=1e-12)
    np.testing.assert_allclose(
        order[::5], reference[:, 1] + 1j * reference[:, 2], atol=2e-10, rtol=0
    )
    assert np.max(np.linalg.norm(components, axis=2)) < 1 + 1e-10
    print(f"Verified {len(times)} samples. Max |2<Sz>| = {np.max(abs(components[:,:,2])):.8f}")

    plt.rcParams.update({"font.size": 13, "axes.titlesize": 15, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.6), layout="constrained")
    spacing = times[1] - times[0]
    for ax, index, label, limit in zip(
        axes, [2, 0, 1], ["z", "x", "y"], [0.031, 1.0, 1.0]
    ):
        im = ax.imshow(
            components[:, :, index].T,
            extent=(-spacing / 2, EARLY_END + spacing / 2, 0.5, N + 0.5),
            origin="lower",
            aspect="auto",
            interpolation="nearest",
            cmap="RdBu_r",
            vmin=-limit,
            vmax=limit,
            rasterized=True,
        )
        ax.set(title=rf"$2\langle S_j^{label}(t)\rangle$", xlabel=r"$Jt$", xlim=(0, EARLY_END))
        ax.set_yticks(np.arange(1, N + 1))
        ticks = [-0.03, 0, 0.03] if index == 2 else [-1, 0, 1]
        fig.colorbar(im, ax=ax, ticks=ticks, pad=0.02, fraction=0.045)
    axes[0].set_ylabel("Bulk site $j$")
    fig.savefig(HERE / "Helix_spin_components.pdf", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    main()
