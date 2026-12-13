# Piano per il coupling shell-solido

Estendere `*SHELL TO SOLID COUPLING` alle shell e alle piastre con rotazioni esplicite, in analisi lineare e `NLGEOM`. Il vincolo deve poter collegare mesh non coincidenti e rispettare le componenti rotazionali effettivamente presenti nella formulazione. Le shell espanse in 3D, come `S8R`, restano fuori dal perimetro.

La patch nel worktree `shell-solid-coupling` supporta già US45 e le facce dei solidi C3D nativi. La prova in trazione con `NLGEOM` esercita il solver con vincoli ancora lineari. Il lavoro prosegue su `origin/master`, branch predefinito del remoto.

## Benchmark di partenza

Riprodurre il caso statico a flessione pura della [guida di verifica Abaqus](https://docs.software.vt.edu/abaqusv2025/English/SIMACAEVERRefMap/simaver-c-shelltosolidcoupling.htm). È una mensola lunga 22 in, larga 1 in e spessa 0,25 in, con E = 30 milioni di psi, Poisson 0,3 e momento di punta di 400 lb·in. La guida fornisce il deck con dieci interfacce e riporta una freccia di punta di −2,49 in in lineare e −2,48 in in NLGEOM. La guida indica −2,40 in come riferimento lineare. Con le dimensioni nominali, la formula di Eulero–Bernoulli a momento costante, −ML²/(2EI) con I = bh³/12, dà −2,47808 in. Verificare questa discrepanza ricostruendo il deck pubblicato prima di fissare una tolleranza.

1. Ricavare dal deck la sequenza dei tratti, l'incastro e l'applicazione del momento. Costruire il caso equivalente in CalculiX con shell a rotazioni esplicite e un riferimento tutto-solido sotto lo stesso carico.
2. Misurare prima il caso lineare sulla patch attuale. Registrare freccia e rotazione in punta, momento di reazione e dipendenza dalla mesh. Se si introduce un caso preliminare a interfaccia singola, dichiararlo come variante e confrontarlo con la soluzione analitica e il riferimento tutto-solido.
3. Ripetere il benchmark con il vincolo finito. I due valori pubblicati sono riferimenti per la risposta strutturale con gli elementi della fonte. Misurare la convergenza di Newton dalle nostre iterazioni. Usare inoltre il moto rigido oltre 180° per verificare la cinematica oltre l'escursione angolare del benchmark.

### Replica lineare a dieci interfacce con abq2ccx

La conversione del [deck originale](https://docs.software.vt.edu/abaqusv2025/English/SIMAINPRefResources/xshell2solid_builtupbeam.inp) con abq2ccx 1.8.2.dev0 al commit `099832b070960f61875fe90e90fd205fa1ea8474` ha prodotto una mesh globale di 3.307 nodi e 1.163 elementi. Il convertitore applica le trasformazioni delle istanze, converte `C3D10M` in `C3D10` con `--approximate` e lascia le coppie di coupling nei commenti.

Lo script `test/prepare_shellsolid_builtup.py` ricostruisce i dieci giunti a partire da quelle coppie e dalle superfici convertite. Sostituisce ciascuna shell a quattro nodi con una US45 e suddivide ogni shell a otto nodi in quattro US45 per utilizzare anche i nodi di mezzeria. Le due superfici shell dell'ultimo giunto confluiscono nello stesso set. Conserva l'incastro, lo spessore di 0,25 in e i carichi del primo step. Il deck risultante contiene un solo step statico lineare.

```sh
python3 /path/to/abq2ccx.py original.inp translated.inp --approximate
python3 test/prepare_shellsolid_builtup.py translated.inp builtup.inp
OMP_NUM_THREADS=1 /path/to/CalculiX builtup
python3 test/prepare_shellsolid_builtup.py translated.inp builtup_8i.inp --brick-type C3D8I
OMP_NUM_THREADS=1 /path/to/CalculiX builtup_8i
```

Entrambe le esecuzioni hanno attivato i dieci giunti, per un totale di 40 nodi shell vincolati. Risposta lineare al nodo centrale di punta, ID 3293 nel deck appiattito:

| Modello | Freccia verticale [in] | Rotazione attorno a X [rad] |
| --- | ---: | ---: |
| CalculiX, ultimo tratto solido C3D8R | −2,043716 | 0,1776163 |
| CalculiX, stesso tratto con C3D8I | −2,057503 | 0,1821973 |
| Abaqus, valore pubblicato | −2,49 | — |

Lo scarto dalla freccia pubblicata è circa il 18%. Il cambio C3D8R → C3D8I modifica la freccia di meno dell'1% e spiega solo una parte dello scarto. Il modello convertito è utilizzabile come punto di partenza e baseline interna. Prima di fissare una tolleranza rispetto ad Abaqus, isolare gli effetti della sostituzione delle shell, dei tetraedri e del coupling ripetuto rispetto a riferimenti omogenei e verificare la trasmissione del momento lungo i tratti. Il caso NLGEOM della fonte resta da ripetere con il vincolo finito.

### Misura preliminare su una sola interfaccia

Con le dimensioni nominali della fonte, la build locale con US45/C3D20R e un giunto a metà lunghezza dà una freccia di punta di −2,46941 in con 4 elementi solidi e 5 elementi shell in larghezza. Il riferimento tutto-solido C3D20R dà −2,46824 in con 4 elementi in larghezza. Portando le due discretizzazioni in larghezza a 8 elementi solidi e 9 shell si ottengono rispettivamente −2,46910 e −2,46883 in. Il risultato è la media della freccia di punta lungo la larghezza al piano medio. Il braccio shell usa 10 elementi in lunghezza, come il braccio solido, e il riferimento tutto-solido ne usa 20. Si applica il momento con carichi nodali rotazionali sulla shell e una coppia di forze distribuita ai lembi sulla faccia del solido di riferimento. Queste misure sono lineari e riguardano il caso preliminare a un giunto.

### Riscontri indipendenti

- **ADINA A.22 e Bathe–Bolourchi (1980).** La mensola rastremata a momento di punta verifica una transizione tra shell a spessore variabile e solidi 3D. La guida riporta −0,02462 in contro −0,02468 in della teoria della trave con Poisson nullo. Usare questo caso come confronto della risposta globale con un elemento di transizione, mantenendo la geometria e dichiarando come viene rappresentata la rastremazione nel modello CalculiX. L'esempio documenta anche una shell senza rigidezza di drilling. [ADINA Verification Manual, A.22](https://docs.bentley.com/LiveContent/web/ADINA%20Examples-v26.00.0/Verification%20Manual/en/topics/verify/a_22_tapered_cantilever_under_tip_load.html), [Bathe–Bolourchi, articolo sulla shell non lineare](https://web.mit.edu/kjb/www/Publications_Prior_to_1998/A_Geometric_and_Material_Nonlinear_Plate_and_Shell_Element.pdf)
- **Dávila (1994) e Cofer–Will (1991).** Gli elementi di transizione collegano le cinematiche shell e solido e permettono di studiare il comportamento sotto carico non lineare. Dávila confronta una cinematica Mindlin–Reissner con una formulazione che ammette lo stiramento nello spessore. Cofer e Will derivano i contributi lineari e geometrici alla rigidezza. Usare questi lavori per discutere gli effetti locali del giunto e la linearizzazione, indicando nel report che la nostra formulazione usa MPC distribuite. [Dávila](https://doi.org/10.1016/0956-0521(94)90050-7), [Cofer–Will](https://doi.org/10.1016/0045-7949(91)90041-J)
- **Yamamoto, Yamada e Matsui (2018).** Il confronto tra shell e solido con il metodo di Nitsche include prove su mensola e riscontri con modelli tutto-solido. Affiancare alla freccia di punta un controllo del campo locale vicino al giunto con mesh via via più fini. Una buona risposta globale può coesistere con perturbazioni locali. [Yamamoto et al.](https://doi.org/10.1007/s00466-018-1585-6)

Per la compatibilità a due rotazioni, verificare l'allineamento del direttore e il trasferimento dei due momenti di flessione ammessi. Il metodo di ADINA A.22 fornisce un confronto fisico per questa cinematica. Per la verifica dell'obiettività, usare un moto rigido sovrapposto anche a una configurazione già deformata. [Ibrahimbegović–Taylor, invarianza rispetto al moto rigido sovrapposto](https://doi.org/10.1016/S0045-7825(02)00442-5)

## 1. Generalizzare il coupling lineare

- Separare la descrizione del bordo shell dalla costruzione del patch solido. La descrizione fornisce nodi, interpolazione sul bordo, spessore, offset e mappa delle componenti rotazionali. Il nucleo comune calcola i pesi e costruisce i vincoli.
- Inventariare tutte le shell e piastre con DOF rotazionali espliciti del ramo. Registrare per ciascuna la cinematica, i tipi di bordo e le modalità geometriche disponibili. US45 e US3 sono i primi casi di verifica, con copertura da estendere a tutte le formulazioni individuate.
- Verificare US45 e US3 sullo stesso problema a mesh non coincidenti, coprendo un quadrilatero e un triangolo.
- Verificare separatamente una cinematica con due rotazioni di flessione e senza drilling. I deck US3 esistenti dichiarano sei DOF, quindi da soli non verificano questo caso.
- Conservare le regressioni lineari per tutte le famiglie C3D già coperte.

## 2. Validare la rotazione finita del patch

- Ricavare posizione e orientamento del patch dalle coordinate deformate. Usare come prima formulazione un fit rigido pesato, con la rotazione del patch applicata anche all'offset tra il suo centro e il nodo shell.
- Verificare che un moto rigido arbitrario sia riprodotto esattamente entro la tolleranza numerica, che la linearizzazione alla configurazione di riferimento recuperi il vincolo attuale e che il Jacobiano concordi con le differenze finite.
- Confrontare i pesi integrati della patch con un'alternativa basata su aree tributarie nodali. La [documentazione del coupling distribuito Abaqus](https://docs.software.vt.edu/abaqusv2026/English/SIMACAECSTRefMap/simacst-c-coupling.htm) descrive aree tributarie e fattori di partecipazione delle facce. Non assumere che coincidano con l'integrale delle funzioni di forma di ordine superiore. Misurare errore del limite lineare, equilibrio e condizionamento su entrambe le pesature prima di scegliere.
- Usare Steinbrecher, Popp e Meier (2022) come precedente metodologico per definire un riferimento materiale nel solido mediante decomposizione polare e linearizzare un vincolo rotazionale obiettivo. Il loro problema è trave–solido e la rotazione deriva dal gradiente di deformazione. Verificare separatamente il nostro fit su una faccia planare, la pesatura e la tangente. [Steinbrecher et al.](https://doi.org/10.1007/s00466-021-02111-4)
- Includere patch planari non collineari e facce quadratiche. Verificare in particolare l'effetto dei pesi di integrazione con segno e diagnosticare i patch per cui l'orientamento è indeterminato.

## 3. Integrare il vincolo in NLGEOM

- Verificare per prima cosa dove il solver assembla le forze di vincolo e come inserire la loro variazione geometrica. La [guida teorica Abaqus](https://abaqus.uclouvain.be/English/SIMACAETHERefMap/simathe-c-distcouplingelem.htm) usa moltiplicatori per forze e momenti, una rotazione incrementale al punto medio e termini geometrici di rigidezza ricavati da un'approssimazione del lavoro virtuale. Per il percorso a eliminazione di CalculiX, derivare il contributo equivalente dal residuo ridotto e confrontare la tangente sotto carico con differenze finite.
- Aggiornare in Newton il residuo e il Jacobiano del vincolo, inclusi i termini dovuti all'offset. Verificare la linearizzazione delle forze di vincolo sotto carico e il contributo alla tangente.
- Condividere l'algebra delle rotazioni con le routine corotazionali esistenti. Il fit del patch resta nel nucleo comune, mentre la ricostruzione delle rotazioni nodali segue la formulazione dell'elemento.
- Per US45, coprire sia la modalità a rotazioni totali sia quella ad aggiornamento incrementale. Verificare che il numero di componenti vincolate corrisponda alla cinematica della shell.

## 4. Aggiungere i benchmark alla CI

- Eseguire un moto rigido oltre 180° con asse obliquo, mesh non coincidenti e offset. Misurare l'errore di posizione e orientamento, le reazioni e l'energia elastica.
- Eseguire una prova di flessione o torsione a grandi rotazioni sotto carico. Verificare il trasferimento dei momenti e registrare i dati di convergenza di Newton e al raffinamento della mesh.
- Eseguire in CI le suite lineare e non lineare. Pubblicare risultati strutturati e PDF come artefatti del workflow.

## 5. Scrivere il report tecnico

- Produrre un PDF breve, autocontenuto e rigenerabile dal codice e dai dati dei test. Includere formulazione, integrazione in CalculiX, elementi verificati, configurazione dei benchmark, metriche, tolleranze e comandi di riproduzione.
- Per ogni bug riscontrato, documentare il caso riproducibile, la causa, la correzione e la regressione che la verifica.
- Distinguere la convergenza di Newton, misurata con residui per iterazione, iterazioni per incremento e riduzioni del passo, dalla convergenza al raffinamento della mesh, misurata su spostamenti, rotazioni e reazioni.
- Confrontare i risultati con benchmark pubblicati e riproducibili, citando geometria, carichi e condizioni al contorno. Se la fonte pubblica solo la risposta strutturale, limitare il confronto a quella e riportare la convergenza di Newton come risultato dei test locali. Generare tabelle e grafici dagli stessi dati prodotti in CI.

## Sequenza di lavoro

La prima patch generalizza il percorso lineare e ne dimostra il riuso con US3. La seconda introduce il vincolo a rotazioni finite, i relativi benchmark e l'aggiornamento del report. Ogni patch deve poter essere verificata nel worktree separato.
