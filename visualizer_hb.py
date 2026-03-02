import pyvista as pv
import numpy as np
import sys

def visualizza_snapshot(filename):
    try:
        with open(filename, 'r') as f:
            lines = f.readlines()
    except FileNotFoundError:
        print(f"Errore: File {filename} non trovato.")
        return

    n_particles = int(lines[0])
    header = lines[1]
    
    # Estraiamo le dimensioni del Lattice (L11, L22, L33)
    # Formato: Lattice="Lx 0 0 0 Ly 0 0 0 Lz"
    lattice_part = header.split('"')[1]
    l_vals = [float(x) for x in lattice_part.split()]
    Lx, Ly, Lz = l_vals[0], l_vals[4], l_vals[8]

    plotter = pv.Plotter(title=f"HB Visualizer - {filename}")
    plotter.set_background("black")

    # Aggiungiamo il box di simulazione (wireframe)
    # Centrato nell'origine se i tuoi dati sono da -L/2 a L/2
    sim_box = pv.Box(bounds=(0, Lx, 0, Ly, 0, Lz))
    plotter.add_mesh(sim_box, color="white", style="wireframe", opacity=0.5)

    for i in range(2, 2 + n_particles):
        parts = lines[i].split()
        # pos: indici 1,2,3 | R: 4-12 | ax: 13,14,15
        pos = np.array([float(x) for x in parts[1:4]])
        R = np.array([float(x) for x in parts[4:13]]).reshape(3, 3)
        semi_axes = np.array([float(x) for x in parts[13:16]])

        # Creiamo il box. PyVista vuole le lunghezze totali dei lati.
        box = pv.Cube(
            center=(0, 0, 0),
            x_length=semi_axes[0] * 2,
            y_length=semi_axes[1] * 2,
            z_length=semi_axes[2] * 2
        )

        # Matrice di trasformazione 4x4
        tf = np.eye(4)
        tf[:3, :3] = R.T  # Inseriamo la rotazione
        tf[:3, 3] = pos # Inseriamo la posizione
        
        box.transform(tf, inplace=True)

        # Colore diverso per distinguere i vicini
        color = "cyan" if i % 2 == 0 else "magenta"
        plotter.add_mesh(box, color="deepskyblue", show_edges=True, edge_color="white")

    # Aggiungiamo gli assi cartesiani di riferimento in un angolo
    plotter.add_axes()
    print(f"Visualizzazione di {n_particles} particelle avviata.")
    plotter.show()

if __name__ == "__main__":
    file_da_aprire = sys.argv[1] if len(sys.argv) > 1 else "snap-0.xyz"
    visualizza_snapshot(file_da_aprire)