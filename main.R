---
title: "Analisi regressiva sul Dataset Sloan Digital Sky Survey - Modello semplificato per la predizione del redshift"
author: "Giovanni Carlucci"
date: "19/02/2025"
output: pdf_document
---

# Abstract
L'elaborato analizza la relazione delle variabili presenti nel dataset Sloan Digital Sky Survey, con l'obbiettivo di individuare un modello semplice per predire il redshift. L'obbiettivo è scegliere un modello con variabili che sono misurabili in modo meno costoso e più semplice rispetto al redshift. Si presuppone che la banda infrarossa vicina, possa avere un ruolo chiave secondo le leggi della fisica. Per individuare possibile inefficenze, l'analisi parte con una pre-elaborazione dei dati, includendo un'analisi esplorativa delle variabili. In questa, vengono eliminati dati mancanti, valori non logici e outliers dove ritenuti utili. Inoltre, le variabili vengono standardizzate per renderle paragonabili e per individuare le loro distribuzioni. Con una regressione lineare multipla vengono individuate variabili eliminabili dal modello, ad esempio tramite correlazione. I risultati mostrano che il modello lineare offre migliori prestazioni rispetto ai modelli polinomiali. Il BIC backward risulta un modello più parsimonioso rispetto all'AIC backward poiché riduce le variabili usate a dodici. Per evitare una eliminazione di variabili affrettatta si attua l'analisi grafica applicando GLASSO e DAG. Il risultato è un modello con sei variabili estremamente significative secondo il p-value, un errore standard residuo di 0.1168 e i valori R quadro pari a 0.9864. Il modello aggiuntivamente include solo variabili associate alla luminosità delle magnitudine, i quali più semplice da misurare. Il risultato soddisfa l'obbiettivo prefissato, il modello riesce a predirre con alto impatto e probabilità il redshift.

# Introduzione
L'analisi dei quasar distanti è di grande rilevanza per anlizzare l'evoluzione dell'universo, poiché questi oggetti estremamente luminosi permettono di osservare l'universo preistorico. I quasar sono nuclei galattici attivi alimentati da buchi neri supermassivi che emettono grandi quantità di radiazione, visibile su un spettro vasto, compreso l'infrarosso vicino. Dato che la loro luce è fortemente influenzata dall'espansione dell'universo, i quasar a redshift elevato (lontani) offrono un'opportunità unica per studiare l'universo ad epoche antiche.

Il caso di studio proposto per questo elaborato analizza la correlazione tra redshift e luminosità nel infrarosso vicino (z) nel dataset "SDSS_QSO" che deriva dalla Sloan Digital Sky Survey (SDSS). SDSS è un progetto astronomico realizzato per la mappatura del cielo, in cui sono stati collezionati dati su millioni di oggetti celesti tra cui anche i quasar. L'obiettivo è esplorare se una maggiore distanza (e quindi un redshift maggiore) si correli con una luminosità più alta nella banda infrarossa vicina, ipotizzando che il redshift possa essere predetto indirettamente da spettri fotometriche in questa banda. Molto probabilmente serviranno delle variabili aggiuntive per predire il redshift in modo accurato. L'obbiettivo è di trovare un modello più parsimonioso possibile con un'accuratezza elevata sul redshift.

Nel contesto di questo studio, si ipotizza che all'aumentare del redshift del quasar, ci sia un incremento della luminosità nelle bande infrarosse, specialmente nella banda infrarossa vicina. Quindi la variabile della magnitudine osservata dovrebbe decrescere. Questa ipotesi si basa sul principio che la luce emessa da oggetti lontani, come i quasar a redshift elevato, subisce uno spostamento verso lunghezze d'onda più lunghe data l'espansione dell'universo; di conseguenza, i quasar con redshift alto appaiono più luminosi nelle bande infrarosse, come la banda z, che si trova nel infrarosso vicino. Se questa correlazione fosse confermata, il modello risultante potrebbe essere utilizzato come predittore per identificare quasar lontani, offrendo un'alternativa più semplice ed economica rispetto alla spettroscopia tradizionale per determinare il redshift.

Questo studio si basa su un dataset pre-elaborato, e dunque i dati disponibili sono stati trattati precedentemente dalla professoressa del corso. Di conseguenza, l'analisi è limitata dalla disponibilità di variabili e dati presenti.

Nel seguente elaborato sono state usate diverse librerie per completare l'analisi e scelta del modello. In seguito sono elencati essi con inclusa anche una descrizione breve sull'utilizzo seguente. 

```{r, echo=TRUE, message=FALSE, warning=FALSE}
library(rio)            # importazione del dataset
library(kableExtra)     # creazione di tabelle
library(tidyr)          # riorganizzazione di dati
library(dplyr)          # manipolazione di dati
library(corrplot)       # visualizzazione di una heatmap 
library(gRim)           # modellazione grafica
library(igraph)         # operazioni su grafi
library(glasso)         # Attuazione glasso
library(bnlearn)        # apprendimento di strutture di reti Bayesiane
```

## Descrizione del dataset
```{r, echo=FALSE}
dati <-import("C:\\Users\\Besitzer\\Downloads\\FSM\\FSM\\SDSS_QSO.RData", trust=TRUE)
first_Fiverows1 <- dati[1:5,1:7]
first_Fiverows2 <- dati[1:5,8:15]
kable(first_Fiverows1, caption="Visualizzazione dataset SDSS-QSO Parte 1", align="c") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"))
kable(first_Fiverows2, caption="Visualizzazione dataset SDSS-QSO Parte 2", align="c") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"))
```

Il dataset analizzato (vedi Table 1 e Table 2) contiene diverse variabili relative alle proprietà fotometriche e radio dei quasar osservati. La variabile SDSS identifica ogni oggetto attraverso le sue coordinate celesti di ascensione retta e declinazione. La variabile z rappresenta il redshift, una misura della distanza cosmologica dell'oggetto, che assume valori positivi e indica lo spostamento verso il rosso della luce a causa dell'espansione dell'universo. Le variabili u_mag, g_mag, r_mag, i_mag e z_mag corrispondono alle magnitudini osservate nelle rispettive bande fotometriche (ultravioletto, verde, rosso, infrarosso e infrarosso vicino), con le relative incertezze indicate da sig_u_mag, sig_g_mag, sig_r_mag, sig_i_mag e sig_z_mag, che forniscono l'errore standard associato a ciascuna misura. I valori di magnitudine più elevati indicano oggetti meno luminosi. Le variabili FIRST e ROSAT rappresentano rispettivamente la luminosità radio, ottenuta dalla survey FIRST, e la luminosità nei raggi X, calcolata come logaritmo del flusso misurato dalla survey ROSAT; valori di -1 e -9 indicano assenza di rilevazione nelle due bande. Infine, la variabile Mp rappresenta la magnitudine assoluta nella banda i, fornendo una stima della luminosità intrinseca del quasar. Le proprietà più importanti delle variabili sono riportate di seguito:

```{r, echo=TRUE}
summary(dati)
```

## Metodo di analisi
L’analisi dei dati proposta si articola in tre fasi principali, ciascuna con obiettivi e metodologie specifiche. In primo luogo, l’analisi esplorativa dei dati consente di comprendere le distribuzioni delle variabili, individuare eventuali valori anomali e gestire i dati mancanti. Attraverso tecniche visive, come istogrammi, scatterplot e boxplot, e il calcolo di statistiche descrittive, si possono identificare pattern rilevanti e valori potenzialmente influenti. Si prevede anche la rimozione di outlier e dati non validi, come anche la standardizzazione dei dati, per renderli paragonabili. 
Successivamente, basandosi sui dati va determinato un modello di regressione lineare multipla. L’identificazione dei predittori avviene tramite l'analisi di correlazioni delle variabili e la selezione di modelli di regressione, come BIC o AIC. 

La conferma del modello selezionato avviene mediante tecniche di modellazione grafica, come il Graphical Lasso, con l’obiettivo di ottenere una rappresentazione parsimoniosa e coerente delle dipendenze tra variabili. Infine, la valutazione del modello si basa su indicatori di performance, tra cui R quadro, R quadro aggiustato e il Test F, per validare la capacità dell’approccio e la capacità del modello di generalizzare su dati sconosciuti. Questi passaggi garantiscono un’analisi rigorosa e replicabile, finalizzata a estrarre informazioni significative dal dataset.

# Pre-Elaborazione die dati e analisi esplorativa delle singole variabili
Per analizzare i dati in modo efficente bisogna evitare rumore, che possono influenzare in modo negativo i risultati. Questi possono derivare, ad esempio da errori di misurazione, problemi nell'inserimento o trasformazione di dati o la presenza di outlier e dati mancanti. Inoltre, è importante rendere tutte le variabili numeriche e standardizzate per poterle paragonare senza influenza di scale differenti. Dato il contesto dell'elaborato non vengono considerati errori o incertezze derivanti dalla misurazione o dalla metodica della collezione di dati, vengono osservati e trattati solo rumori identificabili. Nelle seguenti elaborazioni, analisi, trasformazioni ed eliminazioni viene  considerato il numero di dati rimanenti per evitare di eliminare troppi punti disponibili.
```{r, echo=TRUE}
dim_dataset <- dim(dati)[1]
cat("Dimensione del dataset prima della pre-elaborazione:" , dim(dati))
```

Come prima elaborazione si possono eliminare tutti i data point che non sono completi per evitare imprecisioni a causa di dati mancanti. Il risultato mostra che tutti i dati sono al completo.
```{r, echo=TRUE}
# Rimuove valori mancanti
dati <- na.omit(dati)
cat("Dimensione del dataset:" , dim(dati))
cat("Numero di dati eliminati", dim_dataset-dim(dati)[1])
dim_dataset <- dim(dati)[1]
```

In seguito vengono analizzate tutte le variabili in modo singolare per escludere valori che potrebbero influenzare in modo negativo il modello finale a causa di rumori. In seguito a ciò verranno analizzati gli outlier tra le due variabili sotto osservazione speciale: redshift (z) e infrarosso vicino (z_mag). Tutti i dati vengono standardizati per rendere le variabili paragonabili.

##	SDSS
La variabile SDSS descrive la posizione dell'oggetto celeste ed è una sequenza di caratteri che include il valore decimale delle coordinate della ascesa retta e declinazione. Come specificato precedentemente, l'obbiettivo è separare le informazioni in due valori per ottenere variabili che contengono valori numerici. La variabile SDSS in questo caso è l'unica ad essere non numerica. 
```{r,echo=TRUE}
#Identificazione di variabili non numeriche
non_numeric_vars <- names(dati)[!sapply(dati, is.numeric)]
print(non_numeric_vars)
```

L'operazione di separazione è spiegata di seguito:
```{r, echo=TRUE}
# Divisone della variabile SDSS usando come separatore "+" o "-"
dati_mp <- dati %>%
separate(SDSS, into = c("ASC", "DEC"), sep = "[+-]", remove = FALSE, fill="right") %>%
mutate(
sign = ifelse(grepl("\\+", SDSS), "+", "-"),
DEC = paste0(sign, DEC)
) %>%
select(-sign)
#Conversione numerica
dati_mp <- dati_mp %>%
mutate(
ASC = as.numeric(ASC),
DEC = as.numeric(DEC)
)
# Rimozione della colonna SDSS
dati_mp <- dati_mp %>% select(-SDSS)
```

La nuova tabella possiede una colonna in più, data dalla serparazione:
```{r, echo=TRUE}
print(dati_mp[1:5,1:16])
```

Possiamo analizzare le proprietà principali delle posizioni con il comando summary. Visto che l'identificativo degli oggetti celesti non è utile alla modellazione di dati su questa variabile, le due variabili vengono tenute sotto considerazione di eliminazione in caso non contengano nessuna relazione di correlazione con gli altri dati. Eventualmente, in base alla posizione degli oggetti potrebbero esserci delle ripercussioni sulle variabili osservate.
```{r, echo=TRUE}
summary(dati_mp[1:2])
```

##	Redshift
Il redshift è il fenomeno per cui la lunghezza d'onda della luce proveniente da un oggetto celeste si sposta verso il rosso dello spettro elettromagnetico a causa dell'espansione dell'universo, del moto relativo dell'oggetto rispetto all'osservatore o di effetti gravitazionali. Dato che il focus dell'elaborato è su quasar molto lontani è importante eliminare gli oggetti celesti che sono vicini. Dal momento che, un redshift minore a uno è definito come vicino, vengono eliminate dal dataset tutti gli oggetti con questa condizione. 
```{r, echo=TRUE}
#Eliminazione di tutti gli oggetto con redshift inferiore ad uno
dati_mpQLontani <- dati_mp %>%
  filter(z > 1)
cat("Dimensione del dataset:" ,dim(dati_mpQLontani))
cat("Numero di dati eliminati", dim_dataset-dim(dati_mpQLontani)[1])
dim_dataset <- dim(dati_mpQLontani)[1]
```

In questo caso visualizzare la distribuzione dei dati con un boxplot può portare delle informazioni utili:
```{r, echo=TRUE}
#Visualizzazione boxplot
boxplot(dati_mpQLontani$z, 
        main = "Boxplot del Redshift z", 
        col = "red", 
        border = "darkblue")
summary(dati_mpQLontani[3])
```

Dal Boxplot si evince che la maggiorparte dei Quasar nel nostro dataset hanno dei valori di Redshift tra uno e due. Dalla letteratura si può evincere che si tratti di luce che ha viaggiato tra i 7.8 e 10.5 milliardi di anni. Quindi il dataset è soddisfacente per condurre la nostra ricerca su oggetti preistorici.
Il redshift in questione è sotto osservazione speciale dato il caso di studio. L'analisi dell'interquartile range può essere utile per eliminare possibili outliers che potebbero influenzare negativamente il modello. 
Dal Boxplot si riconosce che non ci sono outliers nei valori bassi del redshift, ma sono presenti nei valori alti. Il nostro caso di studio tende ad analizzare i data point con redshift elevato, tuttavia non può rappresentare un'alternativa logica, che elimini i data point in questo momento senza considerare la variabile dell'infrarosso vicino.

##	FIRST
Come spiegato precedentemente nella variabile FIRST i valori uguale a -1 rappresentano oggetti celesti che non sono stati osservati. Seguendo la logica precedente sulla eliminazione di data point incompleti, si ripuliscono i dati in base a ciò:
```{r, echo=TRUE}
#Eliminazione di tutti i dati senza valori
dati_mpQLontani <- dati_mpQLontani %>%
  filter(FIRST>-1)
cat("Dimensione del dataset:" ,dim(dati_mpQLontani))
cat("Numero di dati eliminati", dim_dataset-dim(dati_mpQLontani)[1])
dim_dataset <- dim(dati_mpQLontani)[1]
summary(dati_mpQLontani[14])
``` 

La variabile FIRST descrive la luminosità radio di una sorgente, FIRST dimostra di avere la maggiorparte dei dati uguale a zero. Tuttavia non è osservabile nessuna radiazione per gli oggetti celesti, ciò si evince dal fatto che il primo e il terzo quartile sono uguali a zero. La variabile FIRST si può considerare come una delle variabili removibili dato che, con questa distribuzione difficilmente può predire efficacemente le altre variabili le quali dimostrano avere distribuzioni diverse. Per evitare di eliminare dati precocemente, la variabile non viene eliminata immediatamente, ma tenuta solo sotto osservazione.

##	Magnitudine assoluta
La magnitudine assoluta è la misura della luminosità intrinseca di un oggetto celeste, espressa come la magnitudine che l'oggetto dovrebbe avere se fosse situato ad una distanza di 10 parsec dalla terra. Data la definizione di quasar secondo una magnitudine assoluta inferiore a -23, vengono eliminati tutti i punti che non soddisfano questa condizione.
```{r,echo=TRUE}
#Visualizzazione della distribuzione
boxplot(dati_mpQLontani$Mp, 
        main = "Boxplot della magnitudine assoluta", 
        col = "lightblue", 
        border = "darkblue")
summary(dati_mpQLontani$Mp)
#Eliminazione dei dati con magnitudine maggiore a 23
dati_mpQLontani <- dati_mpQLontani %>%
  filter(Mp < -23)
cat("Dimensione del dataset:" ,dim(dati_mpQLontani))
cat("Numero di dati eliminati", dim_dataset-dim(dati_mpQLontani)[1])
dim_dataset <- dim(dati_mpQLontani)[1]
```

Avendo in precedenza eliminato molti data point non è presente la necessità di eliminare altri dati sulla base della singola variabile, come outliers, dato che la magnitudine assoluta non è una delle variabili principali che si analizza in questo elaborato. 

##	Bande fotometriche e rispettivi errori standard
Per le bande fotometriche sono riportate nella tabella gli errori standard dovuti alla misurazione; per evitare rumore e rendere il nostro modello più efficiente si eliminano tutti i data point che hanno un errore standard maggiore ad una soglia scelta. Oltre a ciò, è importante eliminare tutti i valori nulli, quindi uguali a zero. Il valore zero indica che non vi è stata osservazione dell'oggetto celeste nella rispettiva banda fotometrica e quindi non è utile alla causa. 
La scelta della soglia è stata fissata al cinque percento dato che, rappresenta uno standard nella statistica. Il dataset è abbastanza sostanzioso per ridurre in modo molto più ampio, anche un'analisi parallela sulla regressione lineare dimostra che non c'è una differenza nell'usare una soglia più alta. 
```{r, echo=TRUE}
#Eliminazione di tutti gli oggetti senza misurazione nelle bande fotometriche
dati_mpQLontani <- dati_mpQLontani %>%
  filter(if_all(c(u_mag, g_mag, r_mag, i_mag, z_mag), ~ . > 0))
dim <- dim(dati_mpQLontani)
cat("Dimensione del dataset prima scelta soglia:" ,dim)
cat("Numero di dati eliminati", dim_dataset-dim(dati_mpQLontani)[1])
dim_dataset <- dim(dati_mpQLontani)[1]

#Eliminazione dei dati con errore di misurazione maggiore al cinque percento
dati_mpQLontani <- dati_mpQLontani %>%
  filter(if_all(c(sig_u_mag/u_mag, sig_g_mag/g_mag, sig_r_mag/r_mag,
                  sig_i_mag/i_mag, sig_z_mag/z_mag), ~ . < 0.05))
cat("Dimensione del dataset:" ,dim(dati_mpQLontani))
cat("Numero di dati eliminati", dim_dataset-dim(dati_mpQLontani)[1])
dim_dataset <- dim(dati_mpQLontani)[1]
```

Per capire meglio la distribuzione delle bande fotometriche possono aiutare dei boxplot:
```{r, echo=TRUE}
#Visualizzazione delle distribuzioni in Boxploz
boxplotDati <- dati_mpQLontani %>%
  select(u_mag, g_mag, r_mag, i_mag, z_mag)
boxplot(boxplotDati, 
        main = "Boxplot delle bande fotometriche", 
        col = c("violet","lightgreen", "red","brown", "darkred") , 
        border = "darkblue")
```

Nella letteratura, si evinche che il Quasar meno luminoso risulta avere una magnitudine di 24.8; Invece il quasar più luminoso dimostra avere una magnitudine di 12.6. Dal Boxplot possiamo intravedere che non ci sono oggetti che superano questi limiti.
Come spiegato anticpatamente con il redshift, bisogna analizzare gli whiskers delle banda fotometrica z_mag. In questo caso si riconosce un numero elevato di outliers nei valori bassi dell'infrarosso vicino, ciò significa che sono relativamente più luminosi. Queste luminosità elevata potrebbero anche derivare da rumori o imprecisioni nelle misurazioni. In questo caso si attua l'interquartile range.

```{r,echo=TRUE}
#Calcolo dell'Interquartile range
iqr_infrared <- IQR(dati_mpQLontani$z_mag)
q1_infrared <- quantile(dati_mpQLontani$z_mag, 0.25)
q3_infrared <- quantile(dati_mpQLontani$z_mag, 0.75)
#Eliminazione dei whiskers
dati_mpQLontani$infrared_outlier <- dati_mpQLontani$z_mag < (q1_infrared - 1.5 * iqr_infrared) | 
                         dati_mpQLontani$z_mag > (q3_infrared + 1.5 * iqr_infrared)
dati_mpQLontani <- subset(dati_mpQLontani,!infrared_outlier)
dati_mpQLontani <- dati_mpQLontani[1:16]
cat("Dimensione del dataset:" ,dim(dati_mpQLontani))
cat("Numero di dati eliminati", dim_dataset-dim(dati_mpQLontani)[1])
dim_dataset <- dim(dati_mpQLontani)[1]
```

##	ROSAT
La variabile ROSAT rappresenta la luminosità nei raggi X calcolata come il logaritmo (in base 10) del flusso osservato nei raggi X morbidi, rilevato dal telescopio ROSAT.
Per la variabile ROSAT si può attuare una procedura simile a quella per la variabile FIRST. L'unica differenza è che i valori inesistenti sono denominati dal valore negativo di nove. 

```{r, echo=TRUE}
#Eliminazione di dati inesistenti
dati_mpQLontaniConROSAT <- dati_mpQLontani %>%
  filter(ROSAT>-9)
cat("Dimensione del dataset:" ,dim(dati_mpQLontaniConROSAT))
pc <- 100*(1-(dim(dati_mpQLontaniConROSAT)[1]/dim(dati_mpQLontani)[1]))
cat("Sono stati eliminati ", pc,"% di dati")
#Visualizzazione in un Boxplot
boxplot(dati_mpQLontaniConROSAT$ROSAT, 
        main = "Boxplot del ROSAT", 
        col = c("lightblue") , 
        border = "darkblue")
dati_mpQLontani <-dati_mpQLontani %>% select(-ROSAT)
``` 

L'azione descritta precedentemente ha causato l'eliminazione del circa 98,21% degli oggetti celesti, ciò rappresenta una eliminazione di dati troppo ampia. Data la probabile inefficenza causata da questa eliminazione, si decide di eliminare la variabile dal dataset usato.
Il boxplot del ROSAT dimostra per le 761 osservazioni restanti una distribuzione sensata. Il dataset minore con la variabile ROSAT presente è stato salvato in una variabile, a parte per poter analizzare sul dataset inferiore se sono presenti relazioni utili per la nostra ricerca. 

##	Osservazioni globali
Per visualizzare la distribuzione il scatterplot tra le due variabili interessate può tornare utile. Osservando la quantità enorme di dati si visualizza anche uno scatterplot dei primi cento punti.

```{r, echo=TRUE}
# Visualizzazione del scatterplot completo
plot(dati_mpQLontani$z, dati_mpQLontani$z_mag, 
     main = "Scatterplot relazione tra Redshift e infrarosso vicino", 
     xlab = "Redshift", 
     ylab = "Infrarosso vicino", 
     col = "blue", 
     pch = 19)

# Visualizzazione del scatterplot completo
data <- dati_mpQLontani[1:100,1:15]
plot(data$z, data$z_mag, 
     main = "Scatterplot relazione tra Redshift e infrarosso vicino", 
     xlab = "Redshift", 
     ylab = "Infrarosso vicino", 
     col = "blue", 
     pch = 19)
```

Analizzando lo scatterplot si intravedeno i punti distribuiti in una nuvola densa a parte alcuni singoli che evidenziano valori alti nel redshift, ma anche valori medi nella magnitudine dell'infrarosso vicino. Dato il caso di studio focalizzato su gli oggetti celesti con redshift elevato i data point non vengono eliminati dal dataset.

Per poter paragonare meglio le variabili tra di loro e comprendere meglio le loro distribuzione, uno strumento da utilizzare può essere la standardizzazione delle variabili, quest'ultima sottrae al valore osservato la media del campione e divide il risultato per la deviazione standard. In seguito si possono osservare le distribuzioni standardizzate, per la visualizzazione vengono usati degli istogrammi:

```{r,echo=TRUE}
#Standardizzazione delle variabili
dati_mpQLontani_St <- as.data.frame(scale(dati_mpQLontani))
dati_mpQLontaniConROSAT_St <- as.data.frame(scale(dati_mpQLontaniConROSAT))

#Visualizzazione degli istogrammi
par(mfrow = c(3, 3))
for (var in colnames(dati_mpQLontani_St)) {
  hist(dati_mpQLontani_St[[var]],
  main = paste(var),
  xlab = var, col = "gray", border = "black")
}
```

Dalle visualizzazioni evincono, che le bande fotometriche sembrano assomigliarsi a distribuzioni normali anche se le bande infrarosse i_mag e z_mag non si comportano in modo simmetrico nei valori positivi. Anche la magnitudine assoluta come forma assomiglia molto ad una distribuzione normale come forma. FIRST, ROSAT, ASC e DEC invece non possiedono nessuna distribuzione identificabile. Tutte le altre variabili, come gli errori standard sembrano convergere per una media, anche se non in modo simmetrico e non sempre con una media uguale a zero. 

##	Risultati 
La pre-elaborazione dei dati ha escluso diversi oggetti che avrebbero potuto evidenziare rumore a causa di valori poco sensati derivanti delle leggi della fisica. Anche valori da definizione non esistenti, sono stati eliminati. Questo ha causato l'eliminazione di quasi il settanta percento dei dati. Nonostante la dimensione sostanziosa del dataset, il quale include quasi ventiquattro mila oggetti, la pre-elaborazione può essere definita soddisfacente. 

```{r, echo=TRUE}
cat("Dimensione del dataset finale:" ,dim(dati_mpQLontani_St))
cat(100*dim(dati_mpQLontani_St)[1]/dim(dati)[1],"% di oggetti rimasti")
```

La pre-elaborazione è inoltre risultata in dati puliti da rumori, standardizzate che possono essere usate in modo efficiente per la regressione lineare. Le distribuzioni conosciute delle singole variabili possono essere prese in considerazione per le seguenti scelte da compiere. Le variabili che sono ad alto rischio di eliminazione sono: ASC, DEC e FIRST. Invece, la variabile ROSAT è solo inclusa in un dataset a parte causa del numero molto ridotto di oggetti che hanno registrato un valore ROSAT, quindi la variabile è anche a rischio eliminazione.

# Regressione Lineare multipla
Per individuare predittori lineari può essere utilizzata la regressione lineare multipla, che include diversi strumenti per poter individuare diverse variabili le quali non aggiungono informazioni utili al modello e possano essere eliminate per semplificare il modello. 

##	Selezione del modello polinomiale
Come primo step bisogna analizzare quale modello si comporti meglio sul dataset utilizzato. Per decidere il grado della nostra funzione viene fatto il paragone tra il modello lineare e il modello polinomiale di grado due:
```{r, echo=TRUE}
lineare_full <- lm(z ~ ., data = dati_mpQLontani_St)
summary(lineare_full)
```

Il risultato del modello lineare dimostra essere già ottimo. Quasi tutte le variabili, a parte ASC (che quindi diventa sempre più candidato per la semplificazione), sono altamente significative, con un p-value molto inferiore a 0.05. Anche i valori R quadro e la statistica F come il p-value del modello sono altamente significativi. L'errore standard rimanente è anche molto basso con 0.118. 

```{r, echo=TRUE}
k=2
poly2 <- lm(z ~ poly(ASC,k)+poly(DEC,k)+poly(u_mag,k)+
              poly(sig_u_mag)+poly(g_mag,k)+poly(sig_g_mag,k)+poly(r_mag)+
              poly(sig_r_mag,k)+poly(i_mag,k)+poly(sig_i_mag)+poly(z_mag)+
              poly(sig_z_mag,k)+poly(FIRST,k)+poly(Mp,k), 
              data = dati_mpQLontani_St)
summary(poly2)
```

Il modello polinomiale migliora leggermente i risultati del modello lineare, ma allo stesso tempo include maggiori variabili e minori gradi di libertà. Dato l'obbiettivo della ricerca, ovvero trovare un modello parsimonioso, il miglioramento di predizione non può giustificare l'aggiunta di complessità. Nelle seguenti analisi verrà usato il modello lineare.
Il modello lineare dimostra un numero elevato di variabili significative, ma l'obbiettivo dell'analisi è trovare un bilanciamento adeguato tra precisione di predizione e semplicità del modello. Una possibile semplificazione può rappresentare l'analisi di correlazione di variabili.

##	Analisi di correlazione di variabili
Per evitare informazioni ridondanti le quali possono distorgere l'inferenza del modello, bisogna analizzare la collineraità delle variabili ed eliminare quelle che dimostrano valori alti di correlazione. La regressione lineare può soffrire di overfitting in caso di troppe variabili ridondanti. Considerando i valori altissimi dei R quadri bisogna analizzare in profondità la correlazione:

```{r,echo=TRUE}
# Calcola la matrice di correlazione con seguente visualizzazione
cor_matrix <- cor(dati_mpQLontani_St)
corrplot(cor_matrix, method = "color", type = "upper", 
         tl.col = "black", tl.srt = 45, addCoef.col = "black", tl.cex = 0.5, 
         number.cex = 0.5)

# Soglia per identificare correlazioni elevate
correlation_threshold <- 0.8
high_corr_pairs <- which(abs(cor_matrix) > correlation_threshold , arr.ind = TRUE)
high_corr_pairs <- high_corr_pairs[high_corr_pairs[, 1] < high_corr_pairs[, 2],]
# Variabili collineari identificate
collinear_vars <- unique(colnames(cor_matrix)[high_corr_pairs[, 2]])
cat("\nVariabili collineari identificate:\n", collinear_vars)
```

La correlazione tra le variabili è identificata tramite la matrice di correlazione, la quale è visualizzata in una heatmap. Rosso e Blu scuri visualizzano correlazioni alte, la soglia per scegliere le variabili correlate è stata fissata a 0.8, dato che questo valore risulta essere uno standard nella letteratura. Le variabili collineari rappresantano informazioni simili e possono essere eliminate. In questo caso la scelta della variabile da tenere nel modello è semplice data la presenza della banda fotometrica di infrarosso vicino (z_mag), che attraversa l'osservazione speciale viene perseverata.

```{r,echo=TRUE}
dati_mpQLontani_St_red <- dati_mpQLontani_St %>% 
  select(-g_mag,-r_mag,-i_mag, -sig_g_mag,-sig_r_mag, -sig_i_mag,-sig_u_mag,-sig_z_mag)
cor_matrix <- cor(dati_mpQLontani_St_red)
corrplot(cor_matrix, method = "color", type = "upper", 
         tl.col = "black", tl.srt = 45, addCoef.col = "black", tl.cex = 0.8, 
         number.cex = 0.8)

```

Altre menzioni interessanti sono la quasi correlazione negativa tra redshift e magnitudine assoluta e sopratutto la quasi inesistenza di una correlazione tra le due variabili sotto osservazione speciale. Anche tutte le variabili che sono risultate a rischio eliminazione nella pre-elaborazione dei dati (ASC, DEC e FIRST) non mostrano relazioni con altre variabili. Nonostante il ROSAT non è presente in questo dataset, sarebbe interessante scoprire se il ROSAT ha correlazioni con altre variabili.

```{r,echo=TRUE}
# Calcola la matrice di correlazione
cor_matrix <- cor(dati_mpQLontaniConROSAT_St)

# Visualizza la matrice
corrplot(cor_matrix, method = "color", type = "upper", 
         tl.col = "black", tl.srt = 45, addCoef.col = "black", tl.cex = 0.5, 
         number.cex = 0.5)

# Soglia per identificare correlazioni elevate
correlation_threshold <- 0.8
high_corr_pairs <- which(abs(cor_matrix) > correlation_threshold, arr.ind = TRUE)
high_corr_pairs <- high_corr_pairs[high_corr_pairs[, 1] < high_corr_pairs[, 2], ]
# Variabili collineari identificate
collinear_vars <- unique(colnames(cor_matrix)[high_corr_pairs[, 2]])
cat("\nVariabili collineari identificate:\n")
print(collinear_vars)
dati_mpQLontaniConROSAT_St_red <- dati_mpQLontaniConROSAT_St %>% 
  select(-g_mag,-r_mag,-i_mag, -sig_g_mag,-sig_r_mag, -sig_i_mag,-sig_z_mag)
cor_matrix <- cor(dati_mpQLontaniConROSAT_St_red)
corrplot(cor_matrix, method = "color", type = "upper", 
         tl.col = "black", tl.srt = 45, addCoef.col = "black", tl.cex = 0.8, number.cex = 0.8)
```

Il ROSAT quindi non ha correlazione. Eliminare le variabili correlate dovrebbe migliorare il modello. I risultati del modello ridotto sono riferiti di seguito:

```{r, echo=TRUE}
#Modello lineare di regressione ridotto
lineare_red <- lm(z ~ ., data = dati_mpQLontani_St_red)
summary(lineare_red)
#calcolo del rapporto di verosimiglianza
logLik_full <- logLik(lineare_full)
logLik_reduced <- logLik(lineare_red)
#Rapporto di verosimiglianza
likelihood_ratio <- -2 * (logLik_reduced - logLik_full)
print(likelihood_ratio)
#Differenza di gradi di libertà
df_mp <- attr(logLik_full, "df") - attr(logLik_reduced, "df")
print(df_mp)
#p-value
p_value_lrt_mp <- pchisq(likelihood_ratio, df = df_mp, lower.tail = FALSE)
cat(p_value_lrt_mp)
```

Il modello ridotto ha valori sicuramente significativi con R quadri alti come anche p-value e statistica F significativi. Tuttavia Bisogna considerare la presenza di variabili non significative come ASC e FIRST. Ma sopratutto, il risultato del rapporto di verosimiglianza non è soddisfacente. Le variabili non vengono eliminate causa la correlazioni, ma tenute sempre sotto considerazione. 
La lista di variabili sotto considerazione è ASC, DEC, FIRST, ROSAT, g_mag, r_mag, i_mag e sig_z_mag.

##	Selezione del modello di regressione
Ci sono diversi strumenti che possono essere usati per selezionare le variabili da includere nel modello. Nel presente studio, per la selezione del modello più adeguato all’analisi dei dati, sono stati impiegati i criteri d'informazione di Akaike (AIC) e Bayesiano (BIC). Questi criteri sono strumenti fondamentali nella scelta del modello ottimale, poiché bilanciano la bontà di adattamento con la complessità del modello, evitando il rischio di overfitting. L’AIC (Akaike Information Criterion) è particolarmente utile quando l’obiettivo è individuare un modello che migliori la capacità predittiva, poiché penalizza in modo meno severo i modelli più complessi. Il BIC (Bayesian Information Criterion), invece, impone una penalizzazione più forte per la complessità del modello, risultando più conservativo e preferibile quando si desidera identificare il modello più parsimonioso in termini di parametri.

Dato che nelle analisi precedenti quasi tutte le variabili sono risultate altamente significative viene scelta la modalità backward per evitare di eliminare variabili importanti per il modello. Una prima analisi viene completata sul dataset che include il ROSAT, per determinare se la variabile è utile o che possa essere eliminata.

```{r,echo=TRUE}
lineare_full_ROSAT <-lm(z ~ ., data = dati_mpQLontaniConROSAT_St)
#Selezione del modello AIC
aic_backward <- step(lineare_full_ROSAT, direction = "backward", trace = 0)
#Selezione del modello BIC
bic_backward <- step(lineare_full_ROSAT, direction = "backward", k =log(nrow(dati_mpQLontaniConROSAT_St)), trace = 0)
summary(aic_backward)
summary(bic_backward)
```

La variabile ROSAT è stata eliminata in entrambi casi e si può procedere con il dataset più sostanzioso. Il nostro obbiettivo è quello di trovare un modello con cui stimare il redshift e che sia semplice. Si sceglie di usare il BIC dato che risulta avere una parsimonia più alta, rispetto all'AIC, senza (quasi) differenza sulla precisione di predizione.

```{r, echo=TRUE}
#Applicazione BIC su dataset completo
bic_backward_full <- step(lineare_full, direction = "backward", 
                          k =log(nrow(dati_mpQLontani_St)), trace = 0)
summary(bic_backward_full)
```

Il BIC riesce a ridurre le variabili a 12 dimostrando comunque valori ottimi con tutte le variabili significative inferiore a 0.05. Gli errori standard delle variabili sono bassissimi come anche il residual standard error, anche l'R-square è molto alto, 0.9875, equivalente al R quadro aggiustato. Il modello tuttavia dimostra avere ancora un numero elevatissimo di variabili tra cui alcune che sono risultate altamente collineari precedentemente. Ciò che impressiona è il fatto che il modello sembra migliorato con meno variabili rispetto al modello pieno analizzato precedentemente. Anche se gli R-square e l'errore standard residuo sono uguali la statistica F è migliorata e il modello è più parsimonioso.

Come spiegato precedentemente sono incluse diverse variabili sotto osservazione di eliminazione, che potrebbero essere eliminate: DEC, FIRST, g_mag, r_mag, i_mag e sig_z_mag. Per semplificare ancora il modello e confermare il modello creato si possono utilizzare visualizzazioni dei modelli per riconoscere altre semplificazioni.

# Modelli grafici di regressione
Il modello che è stato selezionato precedentemente si può visualizzare in un grafo nel seguente modo:

```{r, echo=TRUE}
#Visualizza variabili scelti dal BIC precedentemente
selected_vars <- names(coef(bic_backward_full))
selected_vars <- selected_vars[-1]  # Rimuovi l'intercetta
data_subset <- dati_mpQLontani_St[, c(selected_vars, "z")]
bic_backward_new <- stepwise(cmod(~ .^., data = data_subset),
direction = "backward", k = log(nrow(data_subset)))
summary(bic_backward_new)
#Visualizzazione del grafo
BIC_graph <- bic_backward_new$modelinfo$ug
V(BIC_graph)$name <- bic_backward_new$varNames
plot_graph <- function(graph, title, color) {
plot(graph, main = title,
vertex.size = 30, vertex.label.cex = 0.8,
vertex.color = color, edge.color = "gray50")
}
plot_graph(BIC_graph, "Grafo Selezionato da BIC", "lightgreen")
```

Data la posizione isolata del redshift si possono analizzare in dettaglio gli archi che includono z.

```{r, echo=TRUE}
edges <- as.data.frame(as_edgelist(BIC_graph))
# Stampa solo gli archi che coinvolgono "z"
edges_with_z <- edges[edges$V1 == "z" | edges$V2 == "z", ]

# Visualizza gli archi che coinvolgono "z"
print(edges_with_z)

subgraph <- subGraph(c("sig_z_mag" ,"z_mag" ,"sig_r_mag" ,"g_mag" ,"u_mag","z"), 
                     BIC_graph)
plot(subgraph)
is.triangulated(BIC_graph)
mcs(BIC_graph)
rip(BIC_graph)

```
La visualizzazione mostra che la variabile redshift ha relazioni solo con altre cinque variabili, le quali sono state visualizzate in un grafico a parte. Queste sei variabili risultano essere in una clique avendo relazioni tutte interconnesse. Si può definire che z è indipendente dalle altre variabili tramite i separatori "sig_z_mag" ,"z_mag" ,"sig_r_mag" ,"g_mag" ,"u_mag".  Questo è interessante perché sig_z_mag e g_mag erano tra le variabili possibili all'eliminazione.  DEC, FIRST, r_mag e i_mag invece sono ancora candidati per la semplificazione. Per confermarci questa supposizione si può adottare il GLASSO. 

##	GLASSO
Supponendo che le variabili seguano una distribuzione multivariata normale, il GLASSO massimizza la funzione di verosimiglianza penalizzando con la L1 norm. Per individuare la penalizzazione ottima viene creato un diagramma. La penalizzazione però è un parametro che va scelto con attenzione, quindi viene creato un diagramma che visualizza le diverse opzioni di Rho in relazione con la sparseness. L'obbiettivo è scegliere un valore equilibrato:
```{r,echo=TRUE}
# Calcola la matrice di covarianza e precisione
S <- cov(as.matrix(data_subset))  
# Griglia di valori per rho
rho_grid <- seq(0.1, 1, length.out = 10)
# Loop per calcolare il glasso per ogni rho
results <- lapply(rho_grid, function(rho) {
  glasso(S, rho = rho)
})
# Valuta la sparseness per ogni rho
sparseness <- sapply(results, function(res) {
  sum(res$wi != 0) / length(res$wi)  # Percentuale di connessioni non nulle
})
# Grafico della sparseness in funzione di rho
plot(rho_grid,sparseness, type = "b", main = "Sparseness vs Rho", xlab = "Rho", 
     ylab = "Sparseness")

```

Considerando il grafico visualizzato, Rho viene scelto uguale a 0.6, dato che si dimostra essere una scelta equilibrata, risultando in una sparseness del circa 25% la quale semplifica il modello, senza eliminare troppo aggressivamente relazioni tra variabili.

```{r,echo=TRUE}
# Calcola la matrice di covarianza pesata utilizzando il metodo di massima 
# verosimiglianza (ML)
cov <- cov.wt(data_subset, method = "ML")$cov

# Calcola l'inversa della matrice di covarianza (precision matrix o matrice di 
# concentrazione)
k.cov <- solve(cov)

# Arrotonda i valori della matrice inversa moltiplicati per 100 per facilitarne la 
# lettura
round(100 * k.cov)

# Converte la matrice di covarianza in una matrice di correlazione
c.cov <- cov2cor(cov)

# Applica il metodo Graphical Lasso (glasso) per stimare la matrice di precisione sparsa
# Il parametro rho = 0.6 controlla la penalizzazione (maggiore è rho, 
# più zero vengono introdotti)
res.lasso <- glasso(c.cov, rho = 0.6)

# Crea una matrice booleana di adiacenza per la rete delle variabili
AM <- res.lasso$wi != 0  # Identifica le connessioni tra variabili (diverse da zero)

# Imposta la diagonale della matrice di adiacenza a FALSE per evitare auto-connessioni
diag(AM) <- F

# Assegna i nomi delle variabili alle colonne della matrice di adiacenza
colnames(AM) <- colnames(data_subset)

# Crea un grafo non orientato (undirected) dalla matrice di adiacenza
g <- graph_from_adjacency_matrix(AM, mode = "max", diag = FALSE)

# Disegna il grafo con i nomi delle variabili come etichette per i nodi
plot(g, layout = layout_with_fr, vertex.label = V(g)$name, 
     main = "GLASSO risultante")

# Estrae la lista degli archi dal grafo e la converte in un data frame
edges <- as.data.frame(as_edgelist(g))

# Seleziona solo gli archi che coinvolgono la variabile "z"
edges_with_z <- edges[edges$V1 == "z" | edges$V2 == "z", ]

# Stampa gli archi che coinvolgono la variabile "z"
print(edges_with_z)

```
Le variabili FIRST, DEC, sig_g_mag, sig_i_Mag e sig_r_mag risultano isolate, un risultato prevedibile, non essendo proprietá fisicamente legate al redshift. Dato che FIRST e DEC d'altronde erano anche tra i candidati principali alla semplificazione l'eliminazione viene confermata di seguito:

```{r, echo=TRUE}
#Regressione lineare sul modello scelto dal Glasso
Reduced_Glasso_model <- lm(z~ Mp+z_mag+g_mag+u_mag+i_mag+r_mag+sig_z_mag, 
                           data= data_subset)
summary(Reduced_Glasso_model)
data_subset_glasso <- data_subset[c("z", "Mp","z_mag","g_mag","u_mag","i_mag","r_mag",
                                    "sig_z_mag")]
```

Il modello risulta avere valori ottimi, tutte le variabili presenti sono altamente significative, l'errore standard residuo è pari al modello scelto dal BIC come anche i valori di R quadro. Il modello che segue il glasso, tuttavia è molto più parsimonioso includendo cinque variabili in meno e sopratutto avendo eliminato tutte le variabili ostiche da misurare. 

Un altro dato interessante è l'indipendenza del redshift da tutte le variabili, tranne dalla magnitudine assoluta, ciò sembra essere un risultato strano. Per approfondire queste relazioni e confermare il modello si può attuare il DAG.

## DAG

```{r, echo=TRUE}
#Creazione DAG
hc_dag <- hc(data_subset_glasso, score = "bic-g")
# Visualizza il DAG risultante
dag_adj <- amat(hc_dag)
graph_glasso_DAG <- graph_from_adjacency_matrix(dag_adj, mode = "directed", diag = FALSE)
plot(graph_glasso_DAG,layout = layout_with_fr, edge.arrow.size = 0.5, 
     main = "DAG from Glasso")
```

La visualizzazione del DAG smentisce, come prevedibile, i risultati precedenti e dimostra le relazioni presenti tra il redshift e le variabili ancora presenti. L'unica eccezione è rappresentata da sig_z_mag la quale è seperata da z_mag. Per definizione dei DAG questo rappresenta una indipindenza di z da sig_z_mag. Per leggi fisiche questo risultato sembra essere valido, quindi si decide di eliminare la variabile dal modello che in questo caso, dato ne deriva da un DAG, rappresenta una rete bayesiana. In aggiunta la variabile era anche tra le candidate alla semplificazione:

```{r, echo=TRUE}
#Rete Bayesiana
Reduced_Bayesian_model <- lm(z~ Mp+z_mag+g_mag+u_mag+i_mag+r_mag, data= data_subset_glasso)
summary(Reduced_Bayesian_model)
```

Anche in questo caso i valori del modello sembrano rappresentare in modo quasi ottimale la varianza del redshift. Le variabili sono altamente significative, anche senza sig_z_mag si ritrovano valori di R quadri equivalenti come anche l'erorre standard rimanente. Il p-value è altamente significativo, anche in questo caso la statistica F è migliore per la diminuzione delle variabili a sei. 

Le variabili candidate alla semplificazione rimaste sono: g_mag, r_mag e i_mag, che risultano essere altamente significative. Nonostante ciò, si analizza se l'eliminazione migliora il modello: 

```{r, echo=TRUE}
#Rete Bayesiana
Reduced_Bayesian_model_2 <- lm(z~ Mp+z_mag+u_mag, data= data_subset_glasso)
summary(Reduced_Bayesian_model_2)
```

Il risultato è peggiorato, come si può notare dall'errore standard residuo raddoppiato, i valori R quadri più bassi come anche la statistica F. Nonostante ciò, i valori sono ottimi e rappresentano un modello che predice bene il redshift. Per l'analisi di quasar è comunque essenziale misurare tutte le bande fotometriche. In questo caso la semplificazione non sembra portare valori agguntivi quindi si decide di scegliere come risultato finale il modello più preciso.

Come analisi finale si può aggiungere l'effetto delle variabili sul redshift che sorprendetemente non è molto alto nel infrarosso vicino. Ma le variabili più importanti sembrano essere la magnitudine assoluta e la banda fotometrica infrarossa, che è comunque una banda infrarossa. 

# Risultati e Conclusione
L’analisi condotta ha evidenziato come un approccio di regressione lineare multipla, opportunamente calibrata, possa costituire uno strumento efficace per la previsione del redshift fotometrico basandosi esclusivamente su misurazioni di intensità nelle diverse bande fotometriche. La selezione delle variabili predittive è stata effettuata attraverso i criteri di informazione di Akaike (AIC) e Bayesiano (BIC), garantendo un compromesso ottimale tra capacità predittiva e parsimonia del modello, evitando sovradattamenti che avrebbero potuto comprometterne la generalizzabilità. L’adozione di queste metriche ha permesso di identificare un sottoinsieme ottimale di sei variabili chiave, strettamente correlate al valore di redshift, riducendo al contempo la complessità computazionale del modello.

L’accuratezza del modello risultante è stata valutata attraverso l’indice R quadro e R quadro aggiustato, i quali hanno assunto un valore pari a 0.9864, indicando un eccellente adattamento ai dati e confermando la capacità del modello di spiegare la varianza osservata nel redshift. Parallelamente, il test del Likelihood Ratio (LRT) ha confermato che l’inclusione delle variabili selezionate migliori significativamente le prestazioni rispetto a modelli più semplici, con una differenza statisticamente significativa tra il modello completo e il modello ridotto.

Dal punto di vista metodologico, la costruzione di una matrice di precisione sparsa tramite il metodo Graphical Lasso (GLASSO) ha permesso di visualizzare le connessioni tra variabili in un grafo di dipendenze condizionali, fornendo una rappresentazione strutturata delle relazioni sottostanti tra i predittori e il redshift. Questo approccio ha confermato la robustezza delle variabili selezionate, mostrando che le informazioni contenute nelle bande fotometriche forniscono indizi sufficientemente informativi per stimare il redshift con elevata precisione, riducendo la necessità di osservazioni spettroscopiche dirette.

```{r, echo=TRUE}
#Rete Bayesiana finale risultante 
Reduced_Bayesian_model <- lm(z~ Mp+z_mag+g_mag+u_mag+i_mag+r_mag, data= data_subset_glasso)
summary(Reduced_Bayesian_model)
```
In conclusione, i risultati ottenuti dimostrano la validità dell’approccio fotometrico per la stima del redshift e suggeriscono possibili sviluppi futuri in direzione dell’integrazione con tecniche di machine learning per migliorare ulteriormente la capacità predittiva. Questo metodo rappresenta un’alternativa economica ed efficiente alla spettroscopia tradizionale, potenzialmente applicabile su larga scala per la classificazione automatica di sorgenti astronomiche nell’ambito di survey fotometriche di nuova generazione.
