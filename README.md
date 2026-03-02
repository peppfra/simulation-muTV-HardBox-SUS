# Progetto Simulazione muTV HB
cc -c box_overlap.c && g++ -std=c++17 -O3 sim_muTV_HB.cpp box_overlap.o -o sim_muTV_HB && ./sim_muTV_HB

### FILE cpp NECESSARI
* `sim_muTV_HB.cpp`
* `sim_muTV_HB.hpp` -- qui ci sono le flag **FILM** e **WPROB**
* `params.hpp`
* `particle.hpp`
* `pvector.hpp`
* `pmatrix.hpp`
* `randnumgen.hpp`

### FILE c NECESSARI
* `box_overlap.c`

### SCRIPT PYTHON NECESSARI
* `plot_pressure.py` -- serve per generare il grafico dell'equazione di stato:
  `python3 plot_pressure.py pressure.dat`
* `plot_residuals.py` -- serve per generare il grafico dei residui normalizzati:
  `python3 plot_residuals.py residui_data.dat`
* `plot_W_prob.py` -- serve per generare il grafico delle probabilità W(N) (se flag WPROB è on):
  `python3 plot_W_prob.py W_prob.dat`
* `visualizer_hb_film.py` -- serve per generare il video con tutti i frame salvati (se flag FILM è on):
  `python3 visualizer_hb_film.py` (da solo accede alla cartella snapshots creata)
* `visualizer_hb.py` -- serve per generare il grafico 3D dello snapshot salvato, va chiamato a parte, non è automatico nel codice:
  `python3 visualizer_hb.py snap_64_1_99.xyz` (con i parametri di default in params.hpp, altrimenti snap sarà salvato con un altro nome)

---

### OUTPUT
* I grafici dei plot
* Il video mp4 della simulazione

**Su terminale:**
* Parametri della simulazione e seed utilizzato;
* Tempo di esecuzione della simulazione;
* I conteggi W per ogni bin e ogni finestra + rapporto fra W(N)/W(N-1);
* Esito del chi quadro.

**File dati:**
* `pressure.dat` -- pressioni: medie $\pm$ std
* `W_counters_raw.dat` -- tutti i contatori W, già stampati su terminale
* `W_prob_raw.dat` -- probabilità per ogni bin, calcolate come esatte
* `W_prob.dat` -- probabilità: medie $\pm$ std
* `W_ratio_raw.dat` -- rapporti W(N)/W(N-1) per ogni finestra [N-1, N] e per ogni bin

**Cartella snapshot (per il video mp4):**
* `snap_(N_single_snapshot)_(bin_single_snapshot)_(t).xyz` -- snapshot salvato, il formato era per ovito originariamente, poi adattato a pyvista

---

### ALTRI FILE
* `calculation_v_excl.cpp` -- utilizza la funzione per il calcolo del v_excl numerico in `sim_muTV_HB.hpp`
* `residual_maker.cpp` -- genera il file `residui_data.dat` da `pressure.dat` (utile per debug)

### CARTELLA best
* Raccolta degli output della relazione