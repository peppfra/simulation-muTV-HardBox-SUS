import sys
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D # Importazione corretta qui

def plot_residuals(filename):
    try:
        # Carica dati: colonna 0 = phi, colonna 1 = residuo (mu-teo)/sigma
        data = np.loadtxt(filename, skiprows=1) # Salta l'intestazione
        # Se c'è solo un punto, np.loadtxt restituisce un array 1D, lo forziamo a 2D
        if len(data.shape) == 1:
            data = data.reshape(1, -1)
            
        phi = data[:, 0]
        res = data[:, 1]
    except Exception as e:
        print(f"Errore caricamento dati: {e}")
        return

    plt.figure(figsize=(10, 6))
    
    # Definiamo il colore: verde se entro 2 sigma, rosso se fuori
    colors = ['green' if abs(r) <= 2.0 else 'red' for r in res]

    # Disegna le barre verticali
    for i in range(len(phi)):
        plt.vlines(phi[i], 0, res[i], colors=colors[i], linewidth=2, alpha=0.7)
        plt.plot(phi[i], res[i], 'o', color=colors[i], markersize=6)

    # Linee di riferimento
    plt.axhline(y=0, color='black', linestyle='-', linewidth=1)
    plt.axhline(y=2, color='gray', linestyle='--', alpha=0.5, label=r'$\pm 2\sigma$')
    plt.axhline(y=-2, color='gray', linestyle='--', alpha=0.5)

    plt.xlabel(r'$\phi$', fontsize=12)
    plt.ylabel(r'Residuo Normalizzato $\frac{\mu - Y_{teo}}{\sigma}$', fontsize=12)
    plt.title('Analisi dei Residui: Simulazione vs Viriale', fontsize=14)
    plt.grid(True, linestyle=':', alpha=0.6)
    
    # Creazione della legenda manuale corretta
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', label='Compatibile ($\leq 2\sigma$)',
               markerfacecolor='green', markersize=8),
        Line2D([0], [0], marker='o', color='w', label='Non Compatibile ($> 2\sigma$)',
               markerfacecolor='red', markersize=8),
        Line2D([0], [0], color='gray', linestyle='--', label='Soglia Confidenza')
    ]
    plt.legend(handles=legend_elements, loc='best')

    plt.tight_layout()
    plt.savefig('confronto_viriale.png', dpi=300)
    print("Grafico dei residui salvato come 'confronto_viriale.png'")
    
if __name__ == "__main__":
    if len(sys.argv) > 1:
        plot_residuals(sys.argv[1])
    else:
        print("Uso: python3 plot_residuals.py <nome_file>")