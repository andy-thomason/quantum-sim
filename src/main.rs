//! Hartree-Fock quantum chemistry on small molecules, rendered with Bevy.
//!
//! Keys: 1-4 choose a molecule, =/- add or remove an H atom (2-10), Space toggles geometry relaxation,
//! R resets the geometry, Left/Right nudge the first atom along x.

mod chem;

use bevy::prelude::*;
use chem::{Atom, ScfResult};
use nalgebra::Vector3;

#[derive(Resource)]
struct Molecule {
    name: &'static str,
    atoms: Vec<Atom>,
    initial: Vec<Atom>,
    charge: i32,
    scf: Option<ScfResult>,
    relaxing: bool,
    dirty: bool,
    rebuild: bool,
}

#[derive(Component)]
struct AtomView(usize);

#[derive(Component)]
struct Hud;

fn atom(z: u32, x: f64, y: f64, zc: f64) -> Atom {
    Atom { z, pos: Vector3::new(x, y, zc) }
}

fn preset(key: u8) -> (&'static str, Vec<Atom>, i32) {
    match key {
        1 => ("H2", vec![atom(1, 0.0, 0.0, -1.2), atom(1, 0.0, 0.0, 1.2)], 0),
        2 => ("HeH+", vec![atom(2, 0.0, 0.0, -1.0), atom(1, 0.0, 0.0, 1.5)], 1),
        3 => (
            "H3+",
            vec![atom(1, 1.0, 0.0, 0.0), atom(1, -0.6, 0.9, 0.0), atom(1, -0.5, -0.9, 0.2)],
            1,
        ),
        _ => (
            "H4 (square)",
            vec![atom(1, 1.2, 1.2, 0.0), atom(1, -1.2, 1.2, 0.0), atom(1, -1.2, -1.2, 0.0), atom(1, 1.2, -1.2, 0.0)],
            0,
        ),
    }
}

impl Molecule {
    /// Custom H_n cluster: charge chosen so the electron count is even.
    fn renumber(&mut self) {
        let n = self.atoms.len();
        self.name = Box::leak(format!("H{n} cluster").into_boxed_str());
        self.charge = (n % 2) as i32;
        self.initial = self.atoms.clone();
        self.dirty = true;
        self.rebuild = true;
    }
}

fn load(key: u8) -> Molecule {
    let (name, atoms, charge) = preset(key);
    Molecule {
        name,
        initial: atoms.clone(),
        atoms,
        charge,
        scf: None,
        relaxing: false,
        dirty: true,
        rebuild: true,
    }
}

fn main() {
    App::new()
        .add_plugins(DefaultPlugins.set(WindowPlugin {
            primary_window: Some(Window {
                title: "quantum-sim".into(),
                canvas: Some("#bevy".into()),
                fit_canvas_to_parent: true,
                prevent_default_event_handling: true,
                ..default()
            }),
            ..default()
        }))
        .insert_resource(load(1))
        .add_systems(Startup, setup)
        .add_systems(
            Update,
            (input, simulate, rebuild_views, sync_views, draw_bonds, orbit_camera, update_hud).chain(),
        )
        .run();
}

fn setup(mut commands: Commands) {
    commands.spawn((Camera3d::default(), Transform::from_xyz(0.0, 3.0, 9.0).looking_at(Vec3::ZERO, Vec3::Y)));
    commands.spawn((PointLight { intensity: 8_000_000.0, ..default() }, Transform::from_xyz(6.0, 8.0, 6.0)));
    commands.spawn((
        Text::new(""),
        Hud,
        Node { position_type: PositionType::Absolute, top: Val::Px(12.0), left: Val::Px(12.0), ..default() },
    ));
}

fn input(keys: Res<ButtonInput<KeyCode>>, mut mol: ResMut<Molecule>) {
    for (code, n) in [(KeyCode::Digit1, 1), (KeyCode::Digit2, 2), (KeyCode::Digit3, 3), (KeyCode::Digit4, 4)] {
        if keys.just_pressed(code) {
            *mol = load(n);
        }
    }
    let add = keys.just_pressed(KeyCode::Equal) || keys.just_pressed(KeyCode::NumpadAdd);
    let remove = keys.just_pressed(KeyCode::Minus) || keys.just_pressed(KeyCode::NumpadSubtract);
    if add && mol.atoms.len() < 10 {
        let n = mol.atoms.len();
        let centroid = mol.atoms.iter().map(|a| a.pos).sum::<Vector3<f64>>() / n as f64;
        // Golden-angle spiral direction so successive atoms land in different places.
        let (th, ph) = (n as f64 * 2.399, (1.0 - 2.0 * ((n as f64 * 0.618) % 1.0)).acos());
        let dir = Vector3::new(ph.sin() * th.cos(), ph.sin() * th.sin(), ph.cos());
        mol.atoms.push(Atom { z: 1, pos: centroid + dir * 2.5 });
        mol.renumber();
    }
    if remove && mol.atoms.len() > 2 {
        mol.atoms.pop();
        mol.renumber();
    }
    if keys.just_pressed(KeyCode::Space) {
        mol.relaxing = !mol.relaxing;
    }
    if keys.just_pressed(KeyCode::KeyR) {
        mol.atoms = mol.initial.clone();
        mol.relaxing = false;
        mol.dirty = true;
    }
    let nudge = (keys.pressed(KeyCode::ArrowRight) as i32 - keys.pressed(KeyCode::ArrowLeft) as i32) as f64 * 0.02;
    if nudge != 0.0 {
        mol.atoms[0].pos.x += nudge;
        mol.dirty = true;
    }
}

fn simulate(mut mol: ResMut<Molecule>) {
    if mol.relaxing {
        if let Some(f) = chem::forces(&mol.atoms, mol.charge) {
            // Steepest descent with a capped step (bohr).
            let mut max_f: f64 = 0.0;
            for (a, f) in mol.atoms.iter_mut().zip(&f) {
                max_f = max_f.max(f.norm());
                let step = f * 0.5;
                a.pos += if step.norm() > 0.1 { step.normalize() * 0.1 } else { step };
            }
            if max_f < 1e-3 {
                mol.relaxing = false;
            }
            mol.dirty = true;
        }
    }
    if mol.dirty {
        mol.scf = chem::rhf(&mol.atoms, mol.charge);
        mol.dirty = false;
    }
}

fn rebuild_views(
    mut commands: Commands,
    mut mol: ResMut<Molecule>,
    views: Query<Entity, With<AtomView>>,
    mut meshes: ResMut<Assets<Mesh>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
) {
    if !mol.rebuild {
        return;
    }
    mol.rebuild = false;
    for e in &views {
        commands.entity(e).despawn();
    }
    for (i, a) in mol.atoms.iter().enumerate() {
        let (radius, color) = if a.z == 1 { (0.45, Color::srgb(0.9, 0.9, 0.95)) } else { (0.6, Color::srgb(1.0, 0.6, 0.2)) };
        commands.spawn((
            AtomView(i),
            Mesh3d(meshes.add(Sphere::new(radius))),
            MeshMaterial3d(materials.add(color)),
            Transform::default(),
        ));
    }
}

fn to_vec3(v: &Vector3<f64>) -> Vec3 {
    Vec3::new(v.x as f32, v.y as f32, v.z as f32)
}

fn sync_views(mol: Res<Molecule>, mut views: Query<(&AtomView, &mut Transform)>) {
    for (v, mut t) in &mut views {
        if let Some(a) = mol.atoms.get(v.0) {
            t.translation = to_vec3(&a.pos);
        }
    }
}

fn draw_bonds(mol: Res<Molecule>, mut gizmos: Gizmos) {
    for i in 0..mol.atoms.len() {
        for j in 0..i {
            if (mol.atoms[i].pos - mol.atoms[j].pos).norm() < 2.6 {
                gizmos.line(to_vec3(&mol.atoms[i].pos), to_vec3(&mol.atoms[j].pos), Color::srgb(0.5, 0.8, 1.0));
            }
        }
    }
}

fn orbit_camera(time: Res<Time>, mut cam: Single<&mut Transform, With<Camera3d>>) {
    let t = time.elapsed_secs() * 0.25;
    **cam = Transform::from_xyz(9.0 * t.sin(), 3.0, 9.0 * t.cos()).looking_at(Vec3::ZERO, Vec3::Y);
}

fn update_hud(mol: Res<Molecule>, mut hud: Single<&mut Text, With<Hud>>) {
    let mut s = format!("{}  (charge {:+})\n", mol.name, mol.charge);
    match &mol.scf {
        Some(r) => {
            s += &format!(
                "RHF/STO-3G energy: {:.6} Eh  ({} iterations{})\n",
                r.energy,
                r.iterations,
                if r.converged { "" } else { ", NOT converged" }
            );
            if let Some(e) = r.orbital_energies.first() {
                s += &format!("lowest orbital: {e:.4} Eh\n");
            }
        }
        None => s += "no SCF solution\n",
    }
    if mol.atoms.len() == 2 {
        s += &format!("bond length: {:.4} bohr\n", (mol.atoms[0].pos - mol.atoms[1].pos).norm());
    }
    s += if mol.relaxing { "relaxing...\n" } else { "" };
    s += "\nREADME: github.com/andy-thomason/quantum-sim#readme\n";
    s += "1-4 molecule | =/- add/remove H | Space relax | R reset | Left/Right nudge atom 0";
    hud.0 = s;
}
