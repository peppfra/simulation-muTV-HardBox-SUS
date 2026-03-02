import sys
import matplotlib.pyplot as plt
import numpy as np

if len(sys.argv) < 2:
    print("Usage: python3 plot_W_prob.py <datafile>")
    sys.exit(1)

datafile = sys.argv[1]
N_list, mean_list, std_list = [], [], []
zv_value = "1"  # Valore di default

with open(datafile, 'r') as f:
    for line in f:
        # Estrae zV dalla riga di commento specifica
        if "tilde(z)V =" in line:
            zv_value = line.split('=')[-1].strip()
            continue
        
        # Salta righe vuote o altri commenti
        if line.startswith('#') or not line.strip():
            continue
            
        parts = line.split()
        if len(parts) >= 3:
            try:
                # Struttura: N | Mean_W | Std_W
                N_list.append(float(parts[0]))
                mean_list.append(float(parts[1]))
                std_list.append(float(parts[2]))
            except ValueError:
                continue

# Conversione in array numpy
N_arr = np.array(N_list)
mean_arr = np.array(mean_list)
std_arr = np.array(std_list)

# Creazione del Plot
plt.figure(figsize=(10, 6))

# Plot con barre d'errore
plt.errorbar(N_arr, mean_arr, yerr=std_arr, fmt='-o', capsize=3, 
             label=r'$W(N)$', color='black', ecolor='red', 
             markersize=4, linewidth=1, alpha=0.8)

# Formattazione titolo con zV
try:
    # Formattazione scientifica se il numero è grande/piccolo
    title_val = float(zv_value)
    plt.title(fr"Probability distribution $W(N)$ with $\tilde{{z}}V = {title_val:.0f}$")
except ValueError:
    plt.title(f"Probability distribution W(N) - zV: {zv_value}")

plt.xlabel("N")
plt.ylabel("W(N)")

# Scala lineare (come richiesto, non uso plt.yscale('log'))
plt.grid(True, which="both", ls="--", alpha=0.5)
plt.legend()

# Ottimizzazione layout e salvataggio
plt.tight_layout()
plt.savefig("W_prob_plot.png", dpi=300)
print(f"Grafico generato con successo per zV = {zv_value}")
print("File salvato in: W_prob_plot.png")
plt.show()