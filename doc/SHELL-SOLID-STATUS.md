# Shell-to-solid coupling — stato del lavoro

La patch introduce `*SHELL TO SOLID COUPLING` tra bordi US45 e superfici di elementi solidi C3D tramite MPC distribuite. La selezione delle facce copre esaedri, tetraedri e prismi lineari e quadratici supportati dal solver. Il modello lineare ricava traslazione e rotazione medie dai nodi solidi. La patch modifica anche la stabilizzazione drilling lineare di US45.

I test della patch coprono moto rigido, mesh non coincidenti, trazione, flessione e torsione. La prova assiale in `NLGEOM` usa il vincolo lineare. La formulazione attuale è valida per piccole rotazioni dell'interfaccia. Il supporto alle rotazioni finite e la generalizzazione alle altre shell e piastre con rotazioni esplicite restano da realizzare.

## Risultati

In una mensola elastica lineare di lunghezza 22 in, sezione 1 × 0,25 in, modulo 30 milioni di psi e momento di punta 400 lb·in, la teoria di Eulero–Bernoulli dà −2,47808 in. I modelli omogenei US45 e C3D20R con 22 elementi lungo la lunghezza danno rispettivamente −2,46943 e −2,46856 in. Il modello misto con un giunto e 11 elementi per metà trave dà −2,46978 in.

Il benchmark Abaqus a dieci giunti, convertito con abq2ccx e adattato a US45, dà −2,04372 in rispetto a −2,49 in pubblicati. La conversione approssima il tratto C3D10M con C3D10 e sostituisce le shell Abaqus con US45. L'origine dello scarto resta aperta.

Una serie indipendente con tratti regolari alterni US45–C3D20R mostra una risposta più cedevole quando molti giunti sono accostati. Con dieci giunti, 60 elementi lungo la lunghezza e due in larghezza, la freccia passa da −5,32608 in con un elemento solido nello spessore a −2,49301 in con quattro. L'uso di C3D20 a integrazione piena riduce l'effetto. Si osserva deformazione locale della faccia solida oltre il moto medio imposto alla shell.

I pesi nodali integrati sulle facce quadratiche possono essere negativi. Un esperimento che usa i loro valori assoluti cambia fortemente la risposta e peggiora altri casi. È una prova diagnostica, non una correzione. Sono necessari confronti con una formulazione di pesi o un fit sulla faccia derivati in modo consistente e verificati per equilibrio, moti rigidi, flessione e raffinamento.

## Riproduzione e seguito

Il dettaglio dei benchmark, delle fonti e dei comandi è in [SHELL-SOLID-COUPLING-PLAN.md](SHELL-SOLID-COUPLING-PLAN.md). Gli script `test/run_shellsolid_*reference.py` e `test/run_shellsolid_joint_count.py` generano le prove omogenee e miste. `test/prepare_shellsolid_builtup.py` adatta l'output di abq2ccx per il benchmark Abaqus.

Il PDF `output/pdf/shell-solid-report.pdf` è generato dai primi test della patch. L'aggiornamento con le indagini sulle interfacce multiple, i bug eventualmente risolti e il confronto di convergenza con la letteratura è ancora previsto. La CI contiene i primi test e la generazione del PDF; la sua esecuzione remota deve ancora essere verificata.
