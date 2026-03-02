import pyvista as pv
import numpy as np
import os
import glob

def crea_video_da_snapshots(cartella="snapshots", output_name="simulazione.mp4"):
    # Recupera e ordina i file
    files = sorted(glob.glob(os.path.join(cartella, "snap_*.xyz")))
    if not files:
        print("Nessun file trovato!")
        return

    # Inizializza il plotter
    plotter = pv.Plotter(off_screen=True) # True per non aprire finestre durante il rendering
    plotter.set_background("black")
    
    # Apri il file video
    plotter.open_movie(output_name, framerate=5)

    print(f"Inizio rendering di {len(files)} frame...")

    for filename in files:
        plotter.clear() # Pulisce il frame precedente
        
        with open(filename, 'r') as f:
            lines = f.readlines()

        n_particles = int(lines[0])
        header = lines[1]
        
        # Parsing Header: Lattice e Parametri
        # Esempio header: Lattice="..." phi=0.45 bin=10 step=100 Properties=...
        parts_h = header.split('"')
        l_vals = [float(x) for x in parts_h[1].split()]
        Lx, Ly, Lz = l_vals[0], l_vals[4], l_vals[8]
        
        # Estrazione parametri extra (molto grezza ma efficace)
        info_str = parts_h[2].split("Properties")[0].strip()

        # Box di simulazione
        sim_box = pv.Box(bounds=(0, Lx, 0, Ly, 0, Lz))
        plotter.add_mesh(sim_box, color="white", style="wireframe", opacity=0.3)

        # Testo a schermo (Parametri)
        plotter.add_text(f"N: {n_particles} | {info_str}", 
                         position="upper_left", font_size=10, color="white")

        # Rendering particelle
        for i in range(2, 2 + n_particles):
            p_data = lines[i].split()
            pos = np.array([float(x) for x in p_data[1:4]])
            R = np.array([float(x) for x in p_data[4:13]]).reshape(3, 3)
            semi_axes = np.array([float(x) for x in p_data[13:16]])

            box = pv.Cube(center=(0, 0, 0), 
                         x_length=semi_axes[0]*2, 
                         y_length=semi_axes[1]*2, 
                         z_length=semi_axes[2]*2)
            
            tf = np.eye(4)
            tf[:3, :3] = R.T 
            tf[:3, 3] = pos
            box.transform(tf, inplace=True)

            plotter.add_mesh(box, color="deepskyblue", show_edges=True, edge_color="white")

        plotter.write_frame()
    
    plotter.close()
    print(f"Video salvato come {output_name}")

if __name__ == "__main__":
    crea_video_da_snapshots()