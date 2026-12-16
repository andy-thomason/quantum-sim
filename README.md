# quantum-sim

A small quantum chemistry program that runs in your browser (or natively). It
computes the electronic energy of tiny molecules made of hydrogen and helium,
draws the atoms in 3D with [Bevy](https://bevyengine.org), and lets you let the
atoms move to the shape that has the lowest energy.

You don't need to know any quantum mechanics to use it. This README explains
the ideas, using only school-level maths plus a little linear algebra
(matrices and eigenvectors).

## Controls

| Key | Action |
| --- | --- |
| `1` `2` `3` `4` | Load H₂, HeH⁺, H₃⁺ or a square of four H atoms |
| `=` / `-` | Add or remove a hydrogen atom (2 to 10 atoms) |
| `Space` | Start or stop **relaxing** (atoms move to lower the energy) |
| `R` | Reset the geometry |
| `← →` | Nudge the first atom along the x axis |

The text in the corner shows the energy in **hartree** (Eh), the natural unit
for atoms: 1 Eh ≈ 27.2 eV ≈ 2626 kJ/mol. Distances are in **bohr**
(1 bohr ≈ 0.529 Å, the radius of a hydrogen atom). Lower (more negative)
energy means more stable.

## The problem we are solving

Chemistry is mostly about where electrons go. The rules for electrons come from
quantum mechanics: an electron is not a little ball at a point but described by
a **wavefunction** ψ(x, y, z). The value |ψ|² at a point tells you how likely
you are to find the electron there. You can think of it as a cloud of
probability.

The wavefunction obeys the **Schrödinger equation**, which in its time-independent
form says

    H ψ = E ψ

Here H (the *Hamiltonian*) is an operator that adds up the electron's kinetic
energy and the electric attraction and repulsion it feels. E is the energy.
This is an **eigenvalue problem**, just like finding eigenvectors of a matrix:
only certain special wavefunctions solve it, and each comes with a definite
energy. We want the one with the lowest energy, the *ground state*.

For a single electron around a single nucleus (hydrogen) you can solve this on
paper. For anything with two or more electrons you can't: the electrons repel
each other, so each electron's motion depends on all the others. Approximations
are unavoidable, and this program uses two standard ones.

## Approximation 1: fixed nuclei

Nuclei are about 2000 times heavier than electrons, so they move far more
slowly. We therefore freeze the nuclei in place, solve for the electrons, then
add the simple electrostatic repulsion between the nuclei. This is the
**Born-Oppenheimer approximation**. The result is an energy E(R) that depends
on where the atoms are (R). Pulling two hydrogen atoms apart or pushing them
together changes E, and the lowest point of that curve is the stable bond
length.

## Approximation 2: orbitals and Hartree-Fock

The **Hartree-Fock** method pretends each electron moves independently in the
*average* electric field of the nuclei and all the other electrons. Each
electron then gets its own one-electron wavefunction, called an **orbital**.
Two electrons (spin up and spin down) can share each orbital, so a molecule
with 2n electrons fills the n lowest orbitals. That is why the program only
accepts an even number of electrons ("closed shell").

There is a catch: the average field depends on the orbitals, and the orbitals
depend on the field. We break the circle by iterating.

### The SCF loop (self-consistent field)

1. Guess the electron density (start with none).
2. Use the density to build the **Fock matrix** F, which represents "the energy
   of an electron in the average field".
3. Solve the eigenvalue problem `F C = S C ε`. The eigenvectors `C` are the new
   orbitals, and the eigenvalues `ε` are the orbital energies.
4. Fill the lowest orbitals with electrons to get a new density.
5. If the energy and density stopped changing, stop. Otherwise go to step 2.

When the loop stops, the field produces orbitals that reproduce that same
field. It is *self-consistent*. The program also uses **DIIS**, a trick that
mixes the last few guesses to converge in fewer iterations.

## Basis sets: how a function becomes a list of numbers

A computer can't store "any function". Instead we write each orbital as a
weighted sum of simple, fixed building-block functions, the **basis**:

    orbital = c₁·φ₁ + c₂·φ₂ + …

Now an orbital is just the list of weights c₁, c₂, …, and the equations become
matrix algebra. That is why you see matrices and eigenvalues above. (The matrix
`S`, the *overlap*, appears because the building blocks aren't perfectly
independent of one another.)

We use one building block per atom, called **STO-3G**. Each block is a
"blob" centred on the atom, made by adding three **Gaussians** (bell curves
e^(−α r²)) with fixed widths to imitate the shape of a real hydrogen 1s orbital.
Gaussians are used because the product of two bell curves is another bell
curve, so the awkward integrals needed below can be done exactly with formulas
instead of numerically.

STO-3G is the smallest practical basis, so the answers are rough, but it is
enough to show the right physics. This program has it for H and He only.

## The integrals

Building the Fock matrix needs four kinds of integral over the basis functions:

- **Overlap**: how much two blobs share the same space.
- **Kinetic energy**: how "curved" (wiggly) the blobs are, since sharper
  features mean more kinetic energy.
- **Nuclear attraction**: the pull of each nucleus on an electron in the blobs.
- **Electron repulsion**: the push between pairs of electrons. For N basis
  functions there are about N⁴ of these, which is why bigger molecules get
  expensive quickly. This is the slow part of the code.

All of these reduce to exponentials and the **Boys function** F₀(t), which
involves the error function `erf`.

## From orbitals to a total energy

Once the SCF loop converges, the energy is

    E = (electronic energy from the orbitals) + (repulsion between nuclei)

and this is the number shown on screen.

## Letting the atoms move

If you nudge an atom, the energy changes. The negative slope of the energy,
−dE/dR, is the **force** on that atom, exactly as a ball rolling downhill feels
a force from gravity. We estimate the slope numerically: move the atom a tiny
step each way and see how the energy changes (a *finite difference*).

When you press `Space` the atoms repeatedly step a little way along their
forces, capped to a maximum step. This is **steepest descent**. It stops when
the forces are essentially zero, which is a **geometry optimisation**: the
molecule has found a (locally) stable shape. For H₂ it should settle near a
bond length of 1.35 bohr (0.71 Å), close to the real value of 0.74 Å.

## How accurate is it?

We checked the code against textbook numbers (see `cargo test`):

- H₂ at 1.4 bohr: −1.1167 Eh (matches Szabo & Ostlund's *Modern Quantum Chemistry*)
- HeH⁺ at 1.4632 bohr: −2.8418 Eh (the standard STO-3G value)

Be aware of the limits:

- **Hartree-Fock ignores electron correlation**, the way electrons actively
  dodge each other. Real energies are lower. For many molecules the error is
  small, but it grows when bonds are stretched or broken.
- **Only H and He**, with one basis function each, so no real chemistry beyond
  small hydrogen clusters. Water or methane need p-type orbitals, which aren't
  implemented.
- **The result of a relax can be a local minimum.** Added atoms start spread
  out, so a large cluster may settle in a shape that isn't the best one.
- **Odd atom counts** are given a +1 charge so that the electron count stays
  even.
- It is a teaching tool, not a research code.

## Is this genuinely quantum?

Yes. It solves an approximate Schrödinger equation from first principles. There's
no force field, no springs and no fitted bond lengths. The bond in H₂ exists
because the calculation says the energy is lower that way.

It does compute electron wavefunctions. For H₂ the occupied orbital comes out as

$$\psi(\mathbf r) = \frac{\phi_A(\mathbf r) + \phi_B(\mathbf r)}{\sqrt{2(1+S)}}$$

where φ_A and φ_B are the 1s-like functions on each atom and S is their overlap.
The density |ψ|² contains a cross term, proportional to 2φ_Aφ_B, which piles
charge up *between* the nuclei. That's interference of amplitudes, it's purely
quantum, and it's what holds the molecule together.

But there are qualifications:

- **The wavefunction is approximate.** It's restricted to a single Slater
  determinant built from one basis function per atom, so there's no electron
  correlation.
- **The nuclei are classical.** They're point charges that roll downhill, with no
  zero-point vibration or tunnelling.
- **It's time-independent.** It finds a stationary state for each geometry. The
  relaxation animation is an optimiser running, and isn't how electrons or atoms
  move in time.
- **It's non-relativistic**, which hardly matters for H and He.
- **It runs on a classical computer.** It's quantum mechanics, but not quantum
  computing.
- **You never see the wavefunction.** The spheres and lines are decoration. The
  radii are made up, and a "bond" is drawn whenever two atoms are closer than
  2.6 bohr. The energies and forces are the quantum part. The orbital
  coefficients are computed inside `rhf()` but not displayed.

## Running it

Native (needs Rust and a GPU driver):

    cargo run          # window
    cargo test         # check the physics against known energies

In the browser, the site is built with [Trunk](https://trunkrs.dev) to
WebAssembly and WebGL2:

    rustup target add wasm32-unknown-unknown
    cargo install trunk
    trunk serve --release     # then open http://127.0.0.1:8080

The GitHub Actions workflow in `.github/workflows/pages.yml` builds this and
publishes it to GitHub Pages on every push to `main`. In the repository
settings, set **Pages → Source** to **GitHub Actions**.

The first build compiles all of Bevy and takes a long time. Later builds are
much faster.

## Code map

- `src/chem.rs`: the quantum chemistry. Basis sets, integrals, the SCF loop,
  forces, and the tests.
- `src/main.rs`: the Bevy app. Spheres for atoms, lines for bonds, the on-screen
  text, keyboard input, and the relaxation loop.

## Further reading

- A. Szabo and N. Ostlund, *Modern Quantum Chemistry*. The classic, and it
  works through H₂ in STO-3G by hand.
- T. D. Crawford's programming projects (<https://github.com/CrawfordGroup/ProgrammingProjects>).
- The Psi4Numpy tutorials, for readable reference implementations.
