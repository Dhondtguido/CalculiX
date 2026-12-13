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

### Controllo con trave interamente US45

La stessa mensola, con incastro su tutti i sei DOF, sezione costante e momento totale di 400 lb·in distribuito lungo la punta, fornisce i risultati seguenti. La freccia è la media dei valori nodali al bordo di punta.

| Mesh US45 lungo lunghezza × larghezza | Freccia [in] | Scarto da Eulero–Bernoulli |
| --- | ---: | ---: |
| 22 × 4 | −2,469427 | 0,349% |
| 44 × 8 | −2,471518 | 0,265% |
| 88 × 8 | −2,472227 | 0,236% |
| Teoria Eulero–Bernoulli | −2,478080 | — |

La trave interamente US45 si avvicina al riferimento e alla precedente prova con un solo giunto. Il modello a dieci giunti presenta una risposta più rigida. La differenza fra i due modelli include le diverse mesh, i tratti solidi e i giunti. Per distinguerne gli effetti occorre procedere con modelli a numero di giunti crescente e riferimenti omogenei.

Il caso è rigenerabile con `python3 test/run_shellsolid_shell_reference.py /path/to/CalculiX --keep /path/to/output`.

### Controllo con trave interamente solida

La mensola C3D20R ha incastro su tutti i nodi della faccia di radice e trazione assiale lineare nello spessore sulla faccia di punta. L'integrazione consistente dei carichi nodali conserva forza risultante nulla e momento totale di 400 lb·in. La freccia è mediata lungo la larghezza al piano medio della sezione di punta.

| Mesh C3D20R lunghezza × larghezza × spessore | Freccia [in] | Scarto da Eulero–Bernoulli |
| --- | ---: | ---: |
| 4 × 2 × 2 | −2,442479 | 1,437% |
| 8 × 2 × 2 | −2,458613 | 0,786% |
| 22 × 4 × 2 | −2,468563 | 0,384% |
| 44 × 4 × 2 | −2,470263 | 0,315% |

Per 22 elementi lungo la lunghezza, il confronto con US45 22 × 4 dà −2,469427 in. I riferimenti omogenei sono quindi vicini anche con geometria e carico equivalenti. Lo script si esegue con `python3 test/run_shellsolid_solid_reference.py /path/to/CalculiX --keep /path/to/output`.

### Flessione pura con un giunto, mesh rade

La mensola di 22 in è composta da 11 in di C3D20R e 11 in di US45, con sezioni da 1 × 0,25 in e momento di 400 lb·in applicato alla punta shell. La radice solida è incastrata. La mesh della shell e quella del solido hanno nodi distinti e possono avere suddivisioni diverse lungo la larghezza. Si misurano le medie sulla linea media dell'interfaccia. Le rotazioni sono quelle della shell.

| Elementi lungo ogni metà | Solido larghezza × spessore | Shell in larghezza | Punta [in] | Interfaccia shell [in] | Interfaccia solido [in] | Rotazione shell [rad] |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 2 × 2 | 2 | −2,441748 | −0,601407 | −0,601507 | 0,111336 |
| 4 | 2 × 2 | 2 | −2,460030 | −0,609844 | −0,609952 | 0,112025 |
| 4 | 2 × 2 | 3 | −2,460746 | −0,609929 | −0,609991 | 0,111940 |
| 11 | 4 × 2 | 4 | −2,469778 | −0,614792 | −0,614814 | 0,112351 |
| 22 | 4 × 2 | 4 | −2,472937 | −0,615638 | −0,615657 | 0,112558 |

Per Eulero–Bernoulli la punta vale −2,47808 in, la freccia a metà −0,61952 in e la rotazione in modulo a metà 0,11264 rad. Il caso con quattro elementi per metà è già entro lo 0,73% alla punta, anche con larghezze non coincidenti. I riferimenti omogenei a otto elementi lungo la lunghezza danno −2,46072 in per US45 e −2,45861 in per C3D20R. Questi risultati confermano la risposta globale di un singolo giunto sotto momento. La discrepanza del caso originale a dieci giunti richiede ulteriori controlli su geometria dei patch, successione dei giunti e formulazioni solide.

Esecuzione: `python3 test/run_shellsolid_bending_reference.py /path/to/CalculiX --keep /path/to/output`.

### Numero di giunti e sensibilità alla discretizzazione

Mensola di 22 in con tratti alterni US45 e C3D20R, incastro alla radice e momento di 400 lb·in sulla punta shell. Il numero totale di elementi lungo la lunghezza è fissato per ogni serie. Il solido ha due elementi attraverso lo spessore. Con numero pari di giunti la radice è shell, con numero dispari è solida. Le lunghezze dei tratti sono approssimativamente uniformi.

| Elementi in lunghezza | Elementi in larghezza | 1 giunto | 2 giunti | 5 giunti | 10 giunti |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 60 | 2 | −2,488193 | −2,506624 | −2,558052 | −2,646424 |
| 60 | 4 | −2,474542 | — | −2,489709 | −2,509655 |
| 120 | 4 | −2,479725 | — | −2,512831 | −2,554932 |
| 120 | 8 | −2,473347 | — | −2,480763 | −2,490931 |

I giunti ripetuti aumentano la cedevolezza in questa serie. La risposta dipende dalla discretizzazione relativa dei patch. Con 120 elementi in lunghezza, il passaggio da 4 a 8 elementi in larghezza riduce la cedevolezza supplementare nel caso a dieci giunti. Questi risultati non spiegano la maggiore rigidezza del deck Abaqus convertito. I tratti originali comprendono anche tetraedri e mesh irregolari, e la conversione sostituisce le shell quadratiche. Le diverse condizioni alla radice delle serie pari e dispari vanno considerate nel confronto.

Esecuzione: `python3 test/run_shellsolid_joint_count.py /path/to/CalculiX --axial 120 --width 8 --keep /path/to/output`.

### Sensibilità allo spessore del patch e alla quadratura

Con 10 giunti e 60 elementi lungo la lunghezza, la freccia di punta varia con le suddivisioni del solido attraverso lo spessore.

| Elementi in larghezza | 1 nello spessore | 2 nello spessore | 4 nello spessore |
| ---: | ---: | ---: | ---: |
| 2 | −5,326079 | −2,646424 | −2,493007 |
| 4 | −3,095072 | −2,509655 | −2,476523 |
| 8 | −2,618652 | −2,480768 | −2,473050 |

La soluzione di trave vale −2,47808 in. Con una suddivisione nello spessore la risposta è molto più cedevole, in particolare per mesh rade in larghezza. Questo evidenzia un limite del coupling per queste discretizzazioni, da analizzare tramite distribuzione dei pesi, condizionamento e campo di deformazione dell'interfaccia.

Una compilazione diagnostica con quadratura del patch `nsub=40` anziché 10 riproduce i valori della serie 60 × 2 fino alle cifre stampate, compreso −2,646424 in a 10 giunti e 2 elementi nello spessore. Per quella configurazione il risultato non è spiegato dalla risoluzione di tale quadratura.

La sensibilità delle connessioni flessibili alle mesh solide grossolane è documentata anche per altri approcci. [COMSOL, Connecting Shells and Solids](https://doc.comsol.com/6.3/doc/com.comsol.help.models.sme.shell_solid_connection/shell_solid_connection.html). La documentazione Abaqus raccomanda mesh relativamente fini nello spessore. [Abaqus, Shell-to-Solid Coupling](https://docs.software.vt.edu/abaqusv2026/English/SIMACAECSTRefMap/simacst-c-shelltosolidcoup.htm). Queste osservazioni non dimostrano l'origine quantitativa dell'errore nel presente algoritmo.

### Integrazione del solido e deformazione locale del giunto

Con 10 giunti, 60 elementi lungo la lunghezza e 2 in larghezza, il confronto fra integrazione ridotta e piena dà:

| Elementi nello spessore | C3D20R [in] | C3D20 [in] |
| ---: | ---: | ---: |
| 1 | −5,326079 | −3,536132 |
| 2 | −2,646424 | −2,538922 |
| 4 | −2,493007 | −2,475099 |

Per una verifica locale nel caso con un elemento nello spessore, sulla prima interfaccia, il nodo shell sul bordo laterale ha rotazione di 0,01871 rad attorno alla larghezza. Un moto rigido della sezione darebbe uno spostamento assiale di circa ±0,00234 in alle fibre a z = ±0,125 in. I nodi solidi corrispondenti si spostano invece di circa ±0,00729 in con C3D20R e ±0,00414 in con C3D20. Si osserva quindi una deformazione locale della faccia che la rotazione media del giunto non elimina. Il risultato indica un possibile contributo dei modi a integrazione ridotta, insieme alla flessibilità della formulazione distribuita. Le prove non attribuiscono separatamente i due contributi.

La strumentazione della prima interfaccia del caso C3D20R ha rilevato pesi nodali sia positivi sia negativi. Per un nodo shell esterno, la somma è 0,0625, il minimo −0,0069444 e il massimo 0,0277778. Il patch centrale ha somma 0,125, minimo −0,0069444 e massimo 0,0555556. Questi pesi derivano dall'integrazione delle funzioni di forma quadratiche e non costituiscono da soli una prova di errore.

Esecuzione riproducibile tramite `run_shellsolid_joint_count.solve` con `element_type` C3D20R o C3D20 e `thickness` 1, 2 o 4. Per il campo locale, cambiare l'output in `*NODE PRINT, NSET=NALL`.

### Esperimento diagnostico sui pesi con segno

È stata compilata una variante temporanea che applica il valore assoluto ai pesi nodali integrati prima di costruire centro, tensore e MPC. Non modifica l'integrazione dei pesi né la formulazione nel worktree. L'esperimento conserva 60 elementi lungo la lunghezza, due in larghezza e C3D20R.

| Giunti | Elementi nello spessore | Pesi originali [in] | Valori assoluti [in] |
| ---: | ---: | ---: | ---: |
| 1 | 1 | −2,753846 | −2,467896 |
| 1 | 2 | −2,488193 | −2,475471 |
| 1 | 4 | −2,473628 | −2,480451 |
| 10 | 1 | −5,326079 | −2,466239 |
| 10 | 2 | −2,646424 | −2,519783 |
| 10 | 4 | −2,493007 | −2,561754 |

I pesi negativi influenzano fortemente il caso più rado. Prenderne il valore assoluto cambia anche i risultati sulle mesh più fini e introduce un errore opposto per quattro elementi nello spessore. La modifica è diagnostica, non è una proposta di correzione. Occorre confrontare una formulazione di pesi positivi derivata da quadratura o aree tributarie e verificare costanza, campi lineari, equilibrio e convergenza al raffinamento prima di scegliere una nuova formulazione.

### Riferimenti su pesi e patch quadratici

L'integrazione delle funzioni serendipity quadratiche può produrre forze nodali consistenti negative ai vertici anche per un carico distribuito uniforme. Il segno è una proprietà nota dell'interpolazione e non prova un errore nei carichi consistenti. [University of Alberta, Quadrilateral Elements](https://engcourses-uofa.ca/books/introduction-to-solid-mechanics/finite-element-analysis/two-dimensional-solid-elements/quadrilateral-elements/). Un problema affine è documentato per la diagonalizzazione della massa negli elementi serendipity di ordine superiore, dove la quadratura nodale può produrre masse negative o nulle. Il risultato riguarda la massa e va usato come analogia, non come dimostrazione per le MPC. [Critical assessment of different mass lumping schemes for higher order serendipity finite elements](https://www.sciencedirect.com/science/article/pii/S0045782519301586).

La guida Abaqus descrive pesi basati su aree tributarie e sulla posizione rispetto al bordo shell, senza pubblicare qui una formula completa per le facce quadratiche. Raccomanda almeno due elementi solidi nello spessore e una dimensione della faccia solida dello stesso ordine del lato shell. [Shell-to-solid coupling](https://abaqus.uclouvain.be/English/SIMACAECSTRefMap/simacst-c-shelltosolidcoup.htm).

Per una possibile revisione del giunto, confrontare la media nodale attuale con un fit continuo del moto rigido sulla faccia integrato ai punti di quadratura. La rotazione deve minimizzare l'integrale del quadrato dello scarto fra campo interpolato del solido e moto rigido, con peso geometrico non negativo. Questa variante mantiene i contributi incrociati e non richiede di interpretare l'integrale di una singola funzione di forma come peso positivo. Validare separatamente il trasferimento dei momenti, la riproduzione dei moti rigidi, la flessione pura e le mesh non coincidenti. Non assumere che la variante coincida con Abaqus.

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
