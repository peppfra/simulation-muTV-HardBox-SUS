#!/usr/bin/env python3
"""
Script to plot pressure vs packing fraction from muTV_HB simulation
with error bars and the original legend format.
"""

import sys
import numpy as np
import matplotlib.pyplot as plt

def extract_parameters(datafile):
    """Extract geometric and simulation parameters from header comments"""
    params = {}
    try:
        with open(datafile, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    if '=' in line:
                        parts = line.split('=')
                        key = parts[0].replace('#', '').strip()
                        val = float(parts[1].strip().split()[0])
                        params[key] = val
                else:
                    break
    except Exception as e:
        print(f"Error parsing parameters: {e}", file=sys.stderr)
    return params

def plot_pressure(datafile):
    """Read pressure data (4 columns) and create plot with error bars"""
    
    try:
        params = extract_parameters(datafile)
        v_HB = params.get('v_HB')
        V = params.get('V')
        a = params.get('a', 3.0)
        b = params.get('b', 1.0)
        c = params.get('c', 1.0)
        v_excl_mean=params.get('v_excl_mean')
        v_excl_std=params.get('v_excl_std')
        
        
        if v_HB is None:
            print("Error: Could not extract v_HB from file", file=sys.stderr)
            sys.exit(1)
        
        # Caricamento dati (N, phi, P_mean, P_std)
        data = np.loadtxt(datafile, comments='#', usecols=(0, 1, 2, 3))
        
        # Filtraggio righe con inf o nan nella colonna della pressione o dell'errore
        mask = np.isfinite(data[:, 2]) & np.isfinite(data[:, 3])
        data = data[mask]
        
        N = data[:, 0]
        phi = data[:, 1]
        P_num = data[:, 2]
        P_std = data[:, 3]
        
        # Formula del Volume Escluso (versione 16-16)
        #v_excl = 16*a*b*c + 8*(a*b + a*c + b*c)*(a + b + c)
        
        # Creazione Figura
        fig, ax = plt.subplots(1, 1, figsize=(12, 6))
        
        # Plot numerico con punti e barre d'errore
        # Ho mantenuto il colore blu e lo zorder elevato
        ax.errorbar(phi[0:-1], P_num[0:-1], yerr=P_std[0:-1], fmt='o', color='black', markersize=6, 
                    elinewidth=1, capsize=2, label='Numerical', zorder=3)
        
        # Calcolo curva teorica fluida
        phi_smooth = np.linspace(np.min(phi), np.max(phi), 200)
        P_theo_smooth = (phi_smooth / v_HB) * (1.0 + (phi_smooth / v_HB) * v_excl_mean / 2.0)
        P_theo_smooth_up = (phi_smooth / v_HB) * (1.0 + (phi_smooth / v_HB) * (v_excl_mean+v_excl_std) / 2.0)
        P_theo_smooth_down = (phi_smooth / v_HB) * (1.0 + (phi_smooth / v_HB) * (v_excl_mean-v_excl_std) / 2.0)
        

        
        # Plot teorico con la tua legenda originale
        ax.plot(phi_smooth, P_theo_smooth, 'r--', linewidth=2.5, 
                label='Virial Expansion: $\\phi/v_{HB}(1 + (\\phi/v_{HB} )\cdot v_{excl}/2)$', 
                zorder=2)
        ax.plot(phi_smooth, P_theo_smooth_up, '--', color='orange', linewidth=2.5, 
                label='Virial Expansion: $\\phi/v_{HB}(1 + (\\phi/v_{HB} )\cdot (v_{excl}\pm \sigma_{v_{excl}}) /2)$',
                zorder=2)
        ax.plot(phi_smooth, P_theo_smooth_down, '--', color='orange', linewidth=2.5, zorder=2)

        
        
        # Formattazione assi (originale)
        ax.set_xlabel('$\\phi = N v_{HB}/V$', fontsize=12, fontweight='bold')
        ax.set_ylabel('$\\beta P$', fontsize=12, fontweight='bold')
        ax.set_title('Pressure vs Packing Fraction: Numerical vs Virial Expansion', 
                    fontsize=14, fontweight='bold')
        
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=11, loc='best')
        
        plt.tight_layout()
        
        # Salvataggio e visualizzazione
        output_file = datafile.replace('.dat', '_plot_errors.png')
        plt.savefig(output_file, dpi=150, bbox_inches='tight')
        print(f"Plot saved to: {output_file}")
        plt.show()

    except Exception as e:
        print(f"Error reading or plotting data: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 plot_pressure.py <datafile>")
    else:
        plot_pressure(sys.argv[1])