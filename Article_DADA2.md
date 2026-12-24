R Notebook
================

------------------------------------------------------------------------

# **“Comparing the Healthy Nose and Nasopharynx Microbiota Reveals Continuity As Well As Niche-Specificity”**

------------------------------------------------------------------------

## Résumé de l’article

L’article est une étude comparative du microbiote de la cavité nasale
antérieure et du nasopharynx chez 100 adultes sains via le séquençage
d’amplicon de la région V4 de l’ARNr 16S analysé avec DADA2. Il a été
publié en novembre 2017 dans la revue frontiers in microbiology par De
Boeck et al. Dans cette article, plusieurs variables sont testées comme
l’âge, le sexe, le groupe sanguin, la saison de prélèvement, les
allergies et le tabac.

Les voies respiratoires supérieures abritent un microbiote qui peut
protéger contre les pathogènes ou, au contraire, favoriser certaines
infections. Le nez et le nasopharynx sont deux sites voisins, mais leur
microbiote avait rarement été comparé chez les mêmes personnes.
L’objectif des cherchers, était donc de comparer ces deux niches chez
des adultes en bonne santé.

Pour cela, ils ont prélevé des écouvillons du nez et du nasopharynx chez
des adultes sains de 18 à 65 ans. Après contrôle qualité, 84
échantillons du nez et 92 du nasopharynx ont été conservés. La région V4
du gène de l’ARNr 16S a été amplifiée avec les amorces 515F/806R, puis
séquencée avec Illumina MiSeq en 2 × 250 pb. Les séquences ont été
analysées avec DADA2 (version 1.4.0) pour obtenir des variants de
séquences (ASVs), et la taxonomie a été assignée avec la base de données
SILVA (version 123).

## Principe de DADA2

Le principe de DADA2 (Divisive Amplicon Denoising Algorithm) repose sur
une approche statistique et paramétrique conçue pour corriger les
erreurs de séquençage d’Illumina et identifier, retrouver les vraies
séquences biologiques présentes dans l’échantillon (les ASV, Amplicon
Sequence Variants) en distinguant les variants réels des erreurs de
séquençage, sans passer par le regroupement arbitraire en OTU. Le modèle
s’appuie sur les scores de qualité des lectures pour estimer le taux
d’erreur.

------------------------------------------------------------------------

# **Préparation**

Dans un premier temps, on a téléchargé et importé dans Rstudio les
séquences nucléiques brutes issues du séquençage qui sont les fichiers
fastq trouver sur l’ENA. La liste contient 404 fichiers, soit 202
échantillons (ERR2174430 à ERR2174631), chacun avec son fichier “\_1”
(reads forward) et son fichier “\_2” (reads reverse).

## Apport et chargement des métadonnées

``` r
metadata <- read.csv("/home/rstudio/Article-/SraRunTable.csv", header = TRUE, sep = ",")
```

### Commentaire

Le *SraRunTable.csv* décrit chaque échantillon, c’est lui qui dit quels
échantillons viennent du nez et lesquels du nasopharynx.

Le *read.csv()* permet de lire le tableau. *header = TRUE* indique que
la première ligne contient les noms des colonnes, et *sep = “,”* que les
colonnes sont séparées par des virgules.

### Informations sur les métadonnées

Il y a 202 lignes, une par échantillon, et 37 colonnes. Les colonnes qui
nous intéresse sont “Sample_name” qui contient toute l’information,
codée dans le nom, par exemple CON-100-NF-S-3 et “Run” qui contient les
identifiants ERR2174430 à ERR2174631. C’est la clé pour relier
métadonnées et séquences.

Le motif CON-xx-N-S-x sont les échantillons du nez et il y en a 86. Le
motif CON-xx-NF-S-x sont les échantillons du nasopharynx et il y en a
96. Le motif NC-xx-NA-NA-x sont les contrôles négatifs et il y en a 12.
Le motif PCR-xx-NA-NA-x sont les contrôles PCR et il y en a 8.

------------------------------------------------------------------------

# **Chargement de dada2 et lister les fichiers.**

``` r
library(dada2); packageVersion("dada2")
```

    ## Loading required package: Rcpp

    ## [1] '1.40.0'

*“library(dada2)”* charge le package.

``` r
path <- "/home/rstudio/Article-/data"
# Après avoir décompressé le fichier, on accéde au répertoire contenant les fichiers fastq.
list.files(path)
```

    ##   [1] "ena-file-download-read_run-PRJEB23057-fastq_ftp-20261007-0631.sh"
    ##   [2] "ERR2174430_1.fastq.gz"                                           
    ##   [3] "ERR2174430_2.fastq.gz"                                           
    ##   [4] "ERR2174431_1.fastq.gz"                                           
    ##   [5] "ERR2174431_2.fastq.gz"                                           
    ##   [6] "ERR2174432_1.fastq.gz"                                           
    ##   [7] "ERR2174432_2.fastq.gz"                                           
    ##   [8] "ERR2174433_1.fastq.gz"                                           
    ##   [9] "ERR2174433_2.fastq.gz"                                           
    ##  [10] "ERR2174434_1.fastq.gz"                                           
    ##  [11] "ERR2174434_2.fastq.gz"                                           
    ##  [12] "ERR2174435_1.fastq.gz"                                           
    ##  [13] "ERR2174435_2.fastq.gz"                                           
    ##  [14] "ERR2174436_1.fastq.gz"                                           
    ##  [15] "ERR2174436_2.fastq.gz"                                           
    ##  [16] "ERR2174437_1.fastq.gz"                                           
    ##  [17] "ERR2174437_2.fastq.gz"                                           
    ##  [18] "ERR2174438_1.fastq.gz"                                           
    ##  [19] "ERR2174438_2.fastq.gz"                                           
    ##  [20] "ERR2174439_1.fastq.gz"                                           
    ##  [21] "ERR2174439_2.fastq.gz"                                           
    ##  [22] "ERR2174440_1.fastq.gz"                                           
    ##  [23] "ERR2174440_2.fastq.gz"                                           
    ##  [24] "ERR2174441_1.fastq.gz"                                           
    ##  [25] "ERR2174441_2.fastq.gz"                                           
    ##  [26] "ERR2174442_1.fastq.gz"                                           
    ##  [27] "ERR2174442_2.fastq.gz"                                           
    ##  [28] "ERR2174443_1.fastq.gz"                                           
    ##  [29] "ERR2174443_2.fastq.gz"                                           
    ##  [30] "ERR2174444_1.fastq.gz"                                           
    ##  [31] "ERR2174444_2.fastq.gz"                                           
    ##  [32] "ERR2174445_1.fastq.gz"                                           
    ##  [33] "ERR2174445_2.fastq.gz"                                           
    ##  [34] "ERR2174446_1.fastq.gz"                                           
    ##  [35] "ERR2174446_2.fastq.gz"                                           
    ##  [36] "ERR2174447_1.fastq.gz"                                           
    ##  [37] "ERR2174447_2.fastq.gz"                                           
    ##  [38] "ERR2174448_1.fastq.gz"                                           
    ##  [39] "ERR2174448_2.fastq.gz"                                           
    ##  [40] "ERR2174449_1.fastq.gz"                                           
    ##  [41] "ERR2174449_2.fastq.gz"                                           
    ##  [42] "ERR2174450_1.fastq.gz"                                           
    ##  [43] "ERR2174450_2.fastq.gz"                                           
    ##  [44] "ERR2174451_1.fastq.gz"                                           
    ##  [45] "ERR2174451_2.fastq.gz"                                           
    ##  [46] "ERR2174452_1.fastq.gz"                                           
    ##  [47] "ERR2174452_2.fastq.gz"                                           
    ##  [48] "ERR2174453_1.fastq.gz"                                           
    ##  [49] "ERR2174453_2.fastq.gz"                                           
    ##  [50] "ERR2174454_1.fastq.gz"                                           
    ##  [51] "ERR2174454_2.fastq.gz"                                           
    ##  [52] "ERR2174455_1.fastq.gz"                                           
    ##  [53] "ERR2174455_2.fastq.gz"                                           
    ##  [54] "ERR2174456_1.fastq.gz"                                           
    ##  [55] "ERR2174456_2.fastq.gz"                                           
    ##  [56] "ERR2174457_1.fastq.gz"                                           
    ##  [57] "ERR2174457_2.fastq.gz"                                           
    ##  [58] "ERR2174458_1.fastq.gz"                                           
    ##  [59] "ERR2174458_2.fastq.gz"                                           
    ##  [60] "ERR2174459_1.fastq.gz"                                           
    ##  [61] "ERR2174459_2.fastq.gz"                                           
    ##  [62] "ERR2174460_1.fastq.gz"                                           
    ##  [63] "ERR2174460_2.fastq.gz"                                           
    ##  [64] "ERR2174461_1.fastq.gz"                                           
    ##  [65] "ERR2174461_2.fastq.gz"                                           
    ##  [66] "ERR2174462_1.fastq.gz"                                           
    ##  [67] "ERR2174462_2.fastq.gz"                                           
    ##  [68] "ERR2174463_1.fastq.gz"                                           
    ##  [69] "ERR2174463_2.fastq.gz"                                           
    ##  [70] "ERR2174464_1.fastq.gz"                                           
    ##  [71] "ERR2174464_2.fastq.gz"                                           
    ##  [72] "ERR2174465_1.fastq.gz"                                           
    ##  [73] "ERR2174465_2.fastq.gz"                                           
    ##  [74] "ERR2174466_1.fastq.gz"                                           
    ##  [75] "ERR2174466_2.fastq.gz"                                           
    ##  [76] "ERR2174467_1.fastq.gz"                                           
    ##  [77] "ERR2174467_2.fastq.gz"                                           
    ##  [78] "ERR2174468_1.fastq.gz"                                           
    ##  [79] "ERR2174468_2.fastq.gz"                                           
    ##  [80] "ERR2174469_1.fastq.gz"                                           
    ##  [81] "ERR2174469_2.fastq.gz"                                           
    ##  [82] "ERR2174470_1.fastq.gz"                                           
    ##  [83] "ERR2174470_2.fastq.gz"                                           
    ##  [84] "ERR2174471_1.fastq.gz"                                           
    ##  [85] "ERR2174471_2.fastq.gz"                                           
    ##  [86] "ERR2174472_1.fastq.gz"                                           
    ##  [87] "ERR2174472_2.fastq.gz"                                           
    ##  [88] "ERR2174473_1.fastq.gz"                                           
    ##  [89] "ERR2174473_2.fastq.gz"                                           
    ##  [90] "ERR2174474_1.fastq.gz"                                           
    ##  [91] "ERR2174474_2.fastq.gz"                                           
    ##  [92] "ERR2174475_1.fastq.gz"                                           
    ##  [93] "ERR2174475_2.fastq.gz"                                           
    ##  [94] "ERR2174476_1.fastq.gz"                                           
    ##  [95] "ERR2174476_2.fastq.gz"                                           
    ##  [96] "ERR2174477_1.fastq.gz"                                           
    ##  [97] "ERR2174477_2.fastq.gz"                                           
    ##  [98] "ERR2174478_1.fastq.gz"                                           
    ##  [99] "ERR2174478_2.fastq.gz"                                           
    ## [100] "ERR2174479_1.fastq.gz"                                           
    ## [101] "ERR2174479_2.fastq.gz"                                           
    ## [102] "ERR2174480_1.fastq.gz"                                           
    ## [103] "ERR2174480_2.fastq.gz"                                           
    ## [104] "ERR2174481_1.fastq.gz"                                           
    ## [105] "ERR2174481_2.fastq.gz"                                           
    ## [106] "ERR2174482_1.fastq.gz"                                           
    ## [107] "ERR2174482_2.fastq.gz"                                           
    ## [108] "ERR2174483_1.fastq.gz"                                           
    ## [109] "ERR2174483_2.fastq.gz"                                           
    ## [110] "ERR2174484_1.fastq.gz"                                           
    ## [111] "ERR2174484_2.fastq.gz"                                           
    ## [112] "ERR2174485_1.fastq.gz"                                           
    ## [113] "ERR2174485_2.fastq.gz"                                           
    ## [114] "ERR2174486_1.fastq.gz"                                           
    ## [115] "ERR2174486_2.fastq.gz"                                           
    ## [116] "ERR2174487_1.fastq.gz"                                           
    ## [117] "ERR2174487_2.fastq.gz"                                           
    ## [118] "ERR2174488_1.fastq.gz"                                           
    ## [119] "ERR2174488_2.fastq.gz"                                           
    ## [120] "ERR2174489_1.fastq.gz"                                           
    ## [121] "ERR2174489_2.fastq.gz"                                           
    ## [122] "ERR2174490_1.fastq.gz"                                           
    ## [123] "ERR2174490_2.fastq.gz"                                           
    ## [124] "ERR2174491_1.fastq.gz"                                           
    ## [125] "ERR2174491_2.fastq.gz"                                           
    ## [126] "ERR2174492_1.fastq.gz"                                           
    ## [127] "ERR2174492_2.fastq.gz"                                           
    ## [128] "ERR2174493_1.fastq.gz"                                           
    ## [129] "ERR2174493_2.fastq.gz"                                           
    ## [130] "ERR2174494_1.fastq.gz"                                           
    ## [131] "ERR2174494_2.fastq.gz"                                           
    ## [132] "ERR2174495_1.fastq.gz"                                           
    ## [133] "ERR2174495_2.fastq.gz"                                           
    ## [134] "ERR2174496_1.fastq.gz"                                           
    ## [135] "ERR2174496_2.fastq.gz"                                           
    ## [136] "ERR2174497_1.fastq.gz"                                           
    ## [137] "ERR2174497_2.fastq.gz"                                           
    ## [138] "ERR2174498_1.fastq.gz"                                           
    ## [139] "ERR2174498_2.fastq.gz"                                           
    ## [140] "ERR2174499_1.fastq.gz"                                           
    ## [141] "ERR2174499_2.fastq.gz"                                           
    ## [142] "ERR2174500_1.fastq.gz"                                           
    ## [143] "ERR2174500_2.fastq.gz"                                           
    ## [144] "ERR2174501_1.fastq.gz"                                           
    ## [145] "ERR2174501_2.fastq.gz"                                           
    ## [146] "ERR2174502_1.fastq.gz"                                           
    ## [147] "ERR2174502_2.fastq.gz"                                           
    ## [148] "ERR2174503_1.fastq.gz"                                           
    ## [149] "ERR2174503_2.fastq.gz"                                           
    ## [150] "ERR2174504_1.fastq.gz"                                           
    ## [151] "ERR2174504_2.fastq.gz"                                           
    ## [152] "ERR2174505_1.fastq.gz"                                           
    ## [153] "ERR2174505_2.fastq.gz"                                           
    ## [154] "ERR2174506_1.fastq.gz"                                           
    ## [155] "ERR2174506_2.fastq.gz"                                           
    ## [156] "ERR2174507_1.fastq.gz"                                           
    ## [157] "ERR2174507_2.fastq.gz"                                           
    ## [158] "ERR2174508_1.fastq.gz"                                           
    ## [159] "ERR2174508_2.fastq.gz"                                           
    ## [160] "ERR2174509_1.fastq.gz"                                           
    ## [161] "ERR2174509_2.fastq.gz"                                           
    ## [162] "ERR2174510_1.fastq.gz"                                           
    ## [163] "ERR2174510_2.fastq.gz"                                           
    ## [164] "ERR2174511_1.fastq.gz"                                           
    ## [165] "ERR2174511_2.fastq.gz"                                           
    ## [166] "ERR2174512_1.fastq.gz"                                           
    ## [167] "ERR2174512_2.fastq.gz"                                           
    ## [168] "ERR2174513_1.fastq.gz"                                           
    ## [169] "ERR2174513_2.fastq.gz"                                           
    ## [170] "ERR2174514_1.fastq.gz"                                           
    ## [171] "ERR2174514_2.fastq.gz"                                           
    ## [172] "ERR2174515_1.fastq.gz"                                           
    ## [173] "ERR2174515_2.fastq.gz"                                           
    ## [174] "ERR2174516_1.fastq.gz"                                           
    ## [175] "ERR2174516_2.fastq.gz"                                           
    ## [176] "ERR2174517_1.fastq.gz"                                           
    ## [177] "ERR2174517_2.fastq.gz"                                           
    ## [178] "ERR2174518_1.fastq.gz"                                           
    ## [179] "ERR2174518_2.fastq.gz"                                           
    ## [180] "ERR2174519_1.fastq.gz"                                           
    ## [181] "ERR2174519_2.fastq.gz"                                           
    ## [182] "ERR2174520_1.fastq.gz"                                           
    ## [183] "ERR2174520_2.fastq.gz"                                           
    ## [184] "ERR2174521_1.fastq.gz"                                           
    ## [185] "ERR2174521_2.fastq.gz"                                           
    ## [186] "ERR2174522_1.fastq.gz"                                           
    ## [187] "ERR2174522_2.fastq.gz"                                           
    ## [188] "ERR2174523_1.fastq.gz"                                           
    ## [189] "ERR2174523_2.fastq.gz"                                           
    ## [190] "ERR2174524_1.fastq.gz"                                           
    ## [191] "ERR2174524_2.fastq.gz"                                           
    ## [192] "ERR2174525_1.fastq.gz"                                           
    ## [193] "ERR2174525_2.fastq.gz"                                           
    ## [194] "ERR2174526_1.fastq.gz"                                           
    ## [195] "ERR2174526_2.fastq.gz"                                           
    ## [196] "ERR2174527_1.fastq.gz"                                           
    ## [197] "ERR2174527_2.fastq.gz"                                           
    ## [198] "ERR2174528_1.fastq.gz"                                           
    ## [199] "ERR2174528_2.fastq.gz"                                           
    ## [200] "ERR2174529_1.fastq.gz"                                           
    ## [201] "ERR2174529_2.fastq.gz"                                           
    ## [202] "ERR2174530_1.fastq.gz"                                           
    ## [203] "ERR2174530_2.fastq.gz"                                           
    ## [204] "ERR2174531_1.fastq.gz"                                           
    ## [205] "ERR2174531_2.fastq.gz"                                           
    ## [206] "ERR2174532_1.fastq.gz"                                           
    ## [207] "ERR2174532_2.fastq.gz"                                           
    ## [208] "ERR2174533_1.fastq.gz"                                           
    ## [209] "ERR2174533_2.fastq.gz"                                           
    ## [210] "ERR2174534_1.fastq.gz"                                           
    ## [211] "ERR2174534_2.fastq.gz"                                           
    ## [212] "ERR2174535_1.fastq.gz"                                           
    ## [213] "ERR2174535_2.fastq.gz"                                           
    ## [214] "ERR2174536_1.fastq.gz"                                           
    ## [215] "ERR2174536_2.fastq.gz"                                           
    ## [216] "ERR2174537_1.fastq.gz"                                           
    ## [217] "ERR2174537_2.fastq.gz"                                           
    ## [218] "ERR2174538_1.fastq.gz"                                           
    ## [219] "ERR2174538_2.fastq.gz"                                           
    ## [220] "ERR2174539_1.fastq.gz"                                           
    ## [221] "ERR2174539_2.fastq.gz"                                           
    ## [222] "ERR2174540_1.fastq.gz"                                           
    ## [223] "ERR2174540_2.fastq.gz"                                           
    ## [224] "ERR2174541_1.fastq.gz"                                           
    ## [225] "ERR2174541_2.fastq.gz"                                           
    ## [226] "ERR2174542_1.fastq.gz"                                           
    ## [227] "ERR2174542_2.fastq.gz"                                           
    ## [228] "ERR2174543_1.fastq.gz"                                           
    ## [229] "ERR2174543_2.fastq.gz"                                           
    ## [230] "ERR2174544_1.fastq.gz"                                           
    ## [231] "ERR2174544_2.fastq.gz"                                           
    ## [232] "ERR2174545_1.fastq.gz"                                           
    ## [233] "ERR2174545_2.fastq.gz"                                           
    ## [234] "ERR2174546_1.fastq.gz"                                           
    ## [235] "ERR2174546_2.fastq.gz"                                           
    ## [236] "ERR2174547_1.fastq.gz"                                           
    ## [237] "ERR2174547_2.fastq.gz"                                           
    ## [238] "ERR2174548_1.fastq.gz"                                           
    ## [239] "ERR2174548_2.fastq.gz"                                           
    ## [240] "ERR2174549_1.fastq.gz"                                           
    ## [241] "ERR2174549_2.fastq.gz"                                           
    ## [242] "ERR2174550_1.fastq.gz"                                           
    ## [243] "ERR2174550_2.fastq.gz"                                           
    ## [244] "ERR2174551_1.fastq.gz"                                           
    ## [245] "ERR2174551_2.fastq.gz"                                           
    ## [246] "ERR2174552_1.fastq.gz"                                           
    ## [247] "ERR2174552_2.fastq.gz"                                           
    ## [248] "ERR2174553_1.fastq.gz"                                           
    ## [249] "ERR2174553_2.fastq.gz"                                           
    ## [250] "ERR2174554_1.fastq.gz"                                           
    ## [251] "ERR2174554_2.fastq.gz"                                           
    ## [252] "ERR2174555_1.fastq.gz"                                           
    ## [253] "ERR2174555_2.fastq.gz"                                           
    ## [254] "ERR2174556_1.fastq.gz"                                           
    ## [255] "ERR2174556_2.fastq.gz"                                           
    ## [256] "ERR2174557_1.fastq.gz"                                           
    ## [257] "ERR2174557_2.fastq.gz"                                           
    ## [258] "ERR2174558_1.fastq.gz"                                           
    ## [259] "ERR2174558_2.fastq.gz"                                           
    ## [260] "ERR2174559_1.fastq.gz"                                           
    ## [261] "ERR2174559_2.fastq.gz"                                           
    ## [262] "ERR2174560_1.fastq.gz"                                           
    ## [263] "ERR2174560_2.fastq.gz"                                           
    ## [264] "ERR2174561_1.fastq.gz"                                           
    ## [265] "ERR2174561_2.fastq.gz"                                           
    ## [266] "ERR2174562_1.fastq.gz"                                           
    ## [267] "ERR2174562_2.fastq.gz"                                           
    ## [268] "ERR2174563_1.fastq.gz"                                           
    ## [269] "ERR2174563_2.fastq.gz"                                           
    ## [270] "ERR2174564_1.fastq.gz"                                           
    ## [271] "ERR2174564_2.fastq.gz"                                           
    ## [272] "ERR2174565_1.fastq.gz"                                           
    ## [273] "ERR2174565_2.fastq.gz"                                           
    ## [274] "ERR2174566_1.fastq.gz"                                           
    ## [275] "ERR2174566_2.fastq.gz"                                           
    ## [276] "ERR2174567_1.fastq.gz"                                           
    ## [277] "ERR2174567_2.fastq.gz"                                           
    ## [278] "ERR2174568_1.fastq.gz"                                           
    ## [279] "ERR2174568_2.fastq.gz"                                           
    ## [280] "ERR2174569_1.fastq.gz"                                           
    ## [281] "ERR2174569_2.fastq.gz"                                           
    ## [282] "ERR2174570_1.fastq.gz"                                           
    ## [283] "ERR2174570_2.fastq.gz"                                           
    ## [284] "ERR2174571_1.fastq.gz"                                           
    ## [285] "ERR2174571_2.fastq.gz"                                           
    ## [286] "ERR2174572_1.fastq.gz"                                           
    ## [287] "ERR2174572_2.fastq.gz"                                           
    ## [288] "ERR2174573_1.fastq.gz"                                           
    ## [289] "ERR2174573_2.fastq.gz"                                           
    ## [290] "ERR2174574_1.fastq.gz"                                           
    ## [291] "ERR2174574_2.fastq.gz"                                           
    ## [292] "ERR2174575_1.fastq.gz"                                           
    ## [293] "ERR2174575_2.fastq.gz"                                           
    ## [294] "ERR2174576_1.fastq.gz"                                           
    ## [295] "ERR2174576_2.fastq.gz"                                           
    ## [296] "ERR2174577_1.fastq.gz"                                           
    ## [297] "ERR2174577_2.fastq.gz"                                           
    ## [298] "ERR2174578_1.fastq.gz"                                           
    ## [299] "ERR2174578_2.fastq.gz"                                           
    ## [300] "ERR2174579_1.fastq.gz"                                           
    ## [301] "ERR2174579_2.fastq.gz"                                           
    ## [302] "ERR2174580_1.fastq.gz"                                           
    ## [303] "ERR2174580_2.fastq.gz"                                           
    ## [304] "ERR2174581_1.fastq.gz"                                           
    ## [305] "ERR2174581_2.fastq.gz"                                           
    ## [306] "ERR2174582_1.fastq.gz"                                           
    ## [307] "ERR2174582_2.fastq.gz"                                           
    ## [308] "ERR2174583_1.fastq.gz"                                           
    ## [309] "ERR2174583_2.fastq.gz"                                           
    ## [310] "ERR2174584_1.fastq.gz"                                           
    ## [311] "ERR2174584_2.fastq.gz"                                           
    ## [312] "ERR2174585_1.fastq.gz"                                           
    ## [313] "ERR2174585_2.fastq.gz"                                           
    ## [314] "ERR2174586_1.fastq.gz"                                           
    ## [315] "ERR2174586_2.fastq.gz"                                           
    ## [316] "ERR2174587_1.fastq.gz"                                           
    ## [317] "ERR2174587_2.fastq.gz"                                           
    ## [318] "ERR2174588_1.fastq.gz"                                           
    ## [319] "ERR2174588_2.fastq.gz"                                           
    ## [320] "ERR2174589_1.fastq.gz"                                           
    ## [321] "ERR2174589_2.fastq.gz"                                           
    ## [322] "ERR2174590_1.fastq.gz"                                           
    ## [323] "ERR2174590_2.fastq.gz"                                           
    ## [324] "ERR2174591_1.fastq.gz"                                           
    ## [325] "ERR2174591_2.fastq.gz"                                           
    ## [326] "ERR2174592_1.fastq.gz"                                           
    ## [327] "ERR2174592_2.fastq.gz"                                           
    ## [328] "ERR2174593_1.fastq.gz"                                           
    ## [329] "ERR2174593_2.fastq.gz"                                           
    ## [330] "ERR2174594_1.fastq.gz"                                           
    ## [331] "ERR2174594_2.fastq.gz"                                           
    ## [332] "ERR2174595_1.fastq.gz"                                           
    ## [333] "ERR2174595_2.fastq.gz"                                           
    ## [334] "ERR2174596_1.fastq.gz"                                           
    ## [335] "ERR2174596_2.fastq.gz"                                           
    ## [336] "ERR2174597_1.fastq.gz"                                           
    ## [337] "ERR2174597_2.fastq.gz"                                           
    ## [338] "ERR2174598_1.fastq.gz"                                           
    ## [339] "ERR2174598_2.fastq.gz"                                           
    ## [340] "ERR2174599_1.fastq.gz"                                           
    ## [341] "ERR2174599_2.fastq.gz"                                           
    ## [342] "ERR2174600_1.fastq.gz"                                           
    ## [343] "ERR2174600_2.fastq.gz"                                           
    ## [344] "ERR2174601_1.fastq.gz"                                           
    ## [345] "ERR2174601_2.fastq.gz"                                           
    ## [346] "ERR2174602_1.fastq.gz"                                           
    ## [347] "ERR2174602_2.fastq.gz"                                           
    ## [348] "ERR2174603_1.fastq.gz"                                           
    ## [349] "ERR2174603_2.fastq.gz"                                           
    ## [350] "ERR2174604_1.fastq.gz"                                           
    ## [351] "ERR2174604_2.fastq.gz"                                           
    ## [352] "ERR2174605_1.fastq.gz"                                           
    ## [353] "ERR2174605_2.fastq.gz"                                           
    ## [354] "ERR2174606_1.fastq.gz"                                           
    ## [355] "ERR2174606_2.fastq.gz"                                           
    ## [356] "ERR2174607_1.fastq.gz"                                           
    ## [357] "ERR2174607_2.fastq.gz"                                           
    ## [358] "ERR2174608_1.fastq.gz"                                           
    ## [359] "ERR2174608_2.fastq.gz"                                           
    ## [360] "ERR2174609_1.fastq.gz"                                           
    ## [361] "ERR2174609_2.fastq.gz"                                           
    ## [362] "ERR2174610_1.fastq.gz"                                           
    ## [363] "ERR2174610_2.fastq.gz"                                           
    ## [364] "ERR2174611_1.fastq.gz"                                           
    ## [365] "ERR2174611_2.fastq.gz"                                           
    ## [366] "ERR2174612_1.fastq.gz"                                           
    ## [367] "ERR2174612_2.fastq.gz"                                           
    ## [368] "ERR2174613_1.fastq.gz"                                           
    ## [369] "ERR2174613_2.fastq.gz"                                           
    ## [370] "ERR2174614_1.fastq.gz"                                           
    ## [371] "ERR2174614_2.fastq.gz"                                           
    ## [372] "ERR2174615_1.fastq.gz"                                           
    ## [373] "ERR2174615_2.fastq.gz"                                           
    ## [374] "ERR2174616_1.fastq.gz"                                           
    ## [375] "ERR2174616_2.fastq.gz"                                           
    ## [376] "ERR2174617_1.fastq.gz"                                           
    ## [377] "ERR2174617_2.fastq.gz"                                           
    ## [378] "ERR2174618_1.fastq.gz"                                           
    ## [379] "ERR2174618_2.fastq.gz"                                           
    ## [380] "ERR2174619_1.fastq.gz"                                           
    ## [381] "ERR2174619_2.fastq.gz"                                           
    ## [382] "ERR2174620_1.fastq.gz"                                           
    ## [383] "ERR2174620_2.fastq.gz"                                           
    ## [384] "ERR2174621_1.fastq.gz"                                           
    ## [385] "ERR2174621_2.fastq.gz"                                           
    ## [386] "ERR2174622_1.fastq.gz"                                           
    ## [387] "ERR2174622_2.fastq.gz"                                           
    ## [388] "ERR2174623_1.fastq.gz"                                           
    ## [389] "ERR2174623_2.fastq.gz"                                           
    ## [390] "ERR2174624_1.fastq.gz"                                           
    ## [391] "ERR2174624_2.fastq.gz"                                           
    ## [392] "ERR2174625_1.fastq.gz"                                           
    ## [393] "ERR2174625_2.fastq.gz"                                           
    ## [394] "ERR2174626_1.fastq.gz"                                           
    ## [395] "ERR2174626_2.fastq.gz"                                           
    ## [396] "ERR2174627_1.fastq.gz"                                           
    ## [397] "ERR2174627_2.fastq.gz"                                           
    ## [398] "ERR2174628_1.fastq.gz"                                           
    ## [399] "ERR2174628_2.fastq.gz"                                           
    ## [400] "ERR2174629_1.fastq.gz"                                           
    ## [401] "ERR2174629_2.fastq.gz"                                           
    ## [402] "ERR2174630_1.fastq.gz"                                           
    ## [403] "ERR2174630_2.fastq.gz"                                           
    ## [404] "ERR2174631_1.fastq.gz"                                           
    ## [405] "ERR2174631_2.fastq.gz"                                           
    ## [406] "filtered"

*“path”* indique où se trouvent les fastq, et *“list.files(path)”*
permet de vérifier que R les voit bien.

``` r
fnFs <- sort(list.files(path, pattern="1.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="2.fastq", full.names = TRUE))

sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
length(fnFs); length(fnRs); head(sample.names)
```

    ## [1] 202

    ## [1] 202

    ## [1] "ERR2174430" "ERR2174431" "ERR2174432" "ERR2174433" "ERR2174434"
    ## [6] "ERR2174435"

*fnFs* et *fnRs* sont les listes de chemins des lectures forward et
reverse. *sort()* les met dans le même ordre, ce qui est indispensable
pour que chaque fichier forward soit associé à son reverse.

*sample.names* découpe le nom du fichier au niveau du “\_” et garde la
première partie, ce qui donne ERR2174430.

La dernière ligne de code, c’est une sécurité pour vérifier, pour savoir
si l’étape précédente a bien fonctionné avant de continuer.

------------------------------------------------------------------------

# **Inspecter les profils de qualité de lecture**

## Visualisation des profils de qualité des lectures directes

## Lectures forward

``` r
plotQualityProfile(fnFs[1:2])
```

![](Article_DADA2_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

*plotQualityProfile()* permet d’afficher la qualité des lectures
position par position, pour les 2 premiers fichiers forward.

Ces deux graphique permettent de regarder la qualité du séquençage ADN
le long de la lecture pour les 2 premiers échantillons individuellement.
Concrètement, il montre à quel moment la qualié des données commence à
chuter pour savoir où couper et nettoyer les séquences avant de les
analyser. Les lectures Illumina perdent en qualité vers la fin. On coupe
les reads un peu avant cette chute à l’étape de filtrage.

Les 2 échantillons sont ERR2174430 (qui est l’echantillon du nasopharynx
du participant 100 (CON-100-NF-S-3)) et ERR2174431 (qui est
l’echantillon du nez du participant 100 (CON-100-N-S-3)).

Détails sur les graphiques :

- L’axe horizontal c’est la position dans la lecture, de 1 à environ 250
  pb.
- L’axe vertical c’est le score de qualité (Q-score). Le score Q30
  correspond à une probabilité d’erreur d’une base sur 1000, donc une
  précision de 99,9%.
- Le fond gris est la répartition des scores de qualité à chaque
  position.
- La ligne verte, elle correspond à la moyenne des scores de qualité.
- La ligne orange quand elle est plein c’est la médian et quand elle est
  en pointillés c’est les quartiles 25% et 75%.

## Commentaires

De 0 a environ 150 pb, la moyenne des scores de qualité est très bonne,
autour de Q35-37, donc moins d’une erreur sur 1 000 bases. Puis, à
partir d’environ 150 pb, la qualité commence à baisser, et les lignes
orange (quartiles) plongent par endroits. Une partie des lectures
devient mauvaise. Entre 200 et 240 pb, la moyenne tourne autour de Q30,
ce qui reste correct. Après environ 240 pb, la chute est nette, la
moyenne descend vers Q24.

Le nombre de lectures est de 60203 pour ERR2174430 et de 38473 pour
ERR2174431. C’est bien au-dessus du seuil de 1000 lectures que l’article
utilise pour garder un échantillon.

## Interprétation

Les lectures forward ont une bonne qualité (Q \> 35) jusqu’à environ 150
pb, puis la qualité diminue progressivement, avec une chute nette après
environ 240 pb. On tronquera donc les lectures forward avant cette
position.

La région V4 fait environ 253 pb sans les amorces. Pour que les lectures
forward et reverse se chevauchent au moment de la fusion, il faut que
troncature forward + troncature reverse supérieur ou égale 253 + environ
20 pb.

On a donc de la marge. Par exemple, si on choisi 220 (forward) + 160
(reverse) = 380 pb, soit environ 127 pb de chevauchement. On peut se
permettre de couper les lectures forward vers **220 jusqu’à 240** pour
éliminer la fin de mauvaise qualité.

``` r
plotQualityProfile(fnFs[1:20], aggregate = TRUE)
```

![](Article_DADA2_files/figure-gfm/unnamed-chunk-6-1.png)<!-- -->

*plotQualityProfile()* est la fonction de DADA2 qui trace la qualité des
lectures à chaque position. *fnFs* est la liste des chemins des fichiers
forward (\_1.fastq.gz).*\[1:20\]* sélectionne les 20 premiers fichiers
de cette liste. *aggregate = TRUE* permet de combiner ces 20 fichiers en
un seul profil, au lieu de faire un graphique par fichier.

Ce graphique permet de vérifier la qualité sur un plus grand nombre
d’échantillons, dans un seul graphique car 2 échantillons peuvent ne pas
être représentatifs des 202 échantillons.

Avec *plotQualityProfile(fnFs\[1:2\])*, on n’a regardé que 2
échantillons sur 202. C’est peu et ces deux-là pourraient être
particulièrement bons ou mauvais, et on risque de choisir des paramètres
de filtrage qui ne conviennent pas au reste des données.

Pour regarder plus d’échantillons, on aurai pu écrire *fnFs\[1:20\]*
sans rien d’autre. On aurai obtenu 20 petits graphiques séparés,
difficiles à lire et à comparer. L’option *aggregate = TRUE* résout ce
problème. Elle regroupe les lectures des 20 premier fichiers dans un
seul graphique. On voit ainsi la qualité moyenne sur 20 échantillons
d’un coup, ce qui est plus représentatif et plus lisible.

Le graphique mélange des échantillons du nez et du nasopharynx. Ce n’est
pas un problème, car la qualité des lectures dépend du séquençage et non
de l’origine de l’échantillon. Il permet de vérifier que les paramètres
de troncature choisis conviennent à l’ensemble des échantillons.

## Lectures reverse

``` r
plotQualityProfile(fnRs[1:2])
```

![](Article_DADA2_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

``` r
plotQualityProfile(fnRs[1:20], aggregate = TRUE)
```

![](Article_DADA2_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

## Commentaires

Les 30 premiers cycles posent problème. Les lignes orange descendent
jusqu’à 0 autour des cycles 5 à 30. Un score de 0 correspond à une base
non déterminée (un N). C’est exactement ce que décrit l’article : les
auteurs ont coupé les 35 premières bases de tous les lectures reverse,
car elles contenaient souvent des bases non déterminées. Et le graphique
confirme ce choix. De 35 à environ 150 pb, la qualité moyenne est bonne
(Q32-37), avec quelques creux. Après 150 pb, la qualité baisse
nettement, et après 200 pb elle passe sous Q25.

Comme prévu, les reverse sont moins bons que les forward. C’est
classique avec Illumina.

## Interprétation

Les bases non déterminées (N) sont un problème car DADA2 n’accepte aucun
N. Une lecture qui contient un seul N est éliminé en entier donc si on
ne coupe pas le début des reverse, on risque de perdre beaucoup de reads
à cause de quelques bases au début.

La lecture reverse garde ses bases 36 à 160, ce qui correspond aux
positions 94 à 218 de la région V4 (environ 253 pb). La lecture forward
couvre les positions 1 à 240. Les deux se chevauchent donc sur environ
125 pb, alors que DADA2 n’a besoin que de 12 pb. En revanche, comme on
coupe le début des reverse, les séquences fusionnées seront peut-être un
peu plus courtes que 253 pb.

Pour conclure, les lectures reverse ont une qualité plus faible que les
forward. Leurs 30 premiers cycles contiennent des bases non déterminées
(Q = 0), comme le dit l’article, qu’ils ont retiré les 35 premières
bases des lectures reverse. Après environ 150 pb, la qualité diminue
fortement. On choisit donc *trimLeft = c(0, 35)* et *truncLen = c(240,
160)*. Le chevauchement d’environ 125 pb reste largement suffisant pour
fusionner les paires.

------------------------------------------------------------------------

# **Filtrer et découper**

``` r
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

Ici, on ne filtre pas encore. On prépare seulement les noms et
l’emplacement des futurs fichiers filtrés.

\*paste0(sample.names, “\_F_filt.fastq.gz”)\* permet de coller chaque
nom d’échantillon avec la fin \*\_F_filt.fastq.gz\*, ce qui donne par
exemple ERR2174430_F_filt.fastq.gz.

On définit les noms et l’emplacement des fichiers filtrés, qui seront
enregistrés dans un sous-dossier *filtered*. Chaque chemin est nommé par
l’identifiant de son échantillon, pour que les résultats des étapes
suivantes gardent ces noms.

``` r
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(240,156),
                     trimLeft = c(0, 35), maxN=0, maxEE=c(2,2), 
                     truncQ=2, rm.phix=TRUE,
                     compress=TRUE, multithread=FALSE) 
head(out)
```

    ##                       reads.in reads.out
    ## ERR2174430_1.fastq.gz    60203     42619
    ## ERR2174431_1.fastq.gz    38473     25377
    ## ERR2174432_1.fastq.gz    58365     39784
    ## ERR2174433_1.fastq.gz    55129     37321
    ## ERR2174434_1.fastq.gz    64880     44648
    ## ERR2174435_1.fastq.gz    21583     13713

``` r
saveRDS(out, "out_filterAndTrim.rds")
```

On a choisi *truncLen = c(240, 160)* car les letures forward sont
correct jusqu’à environ 240 pb et les lectures revers chute après
environ 150-160 pb.*trimLeft = c(0, 35)*,car il y a des bases non
déterminées (N) au début des reverse. *maxN = 0* car DADA2 n’accepte pas
les bases non déterminées (N). On a choisi maxEE = c(2, 2) alors que
l’article utilise 3 qui est un peu plus permissif.

head(out) affiche, pour les premiers échantillons, le nombre de reads
avant (reads.in) et après (reads.out) le filtrage.

Cette étape est longue car elle traite plus de 10 millions de lectures
répartis dans 404 fichiers. Chaque lecture est tronqué, filtré selon sa
qualité. C’est pour cela que l’on a utilisé le ligne de code
*saveRDS(out, “out_filterAndTrim.rds”)* pour éviter de tout relancer.
Ensuite, pour ne pas refaire le filtrage à chaque fois que l’on génère
le md (Knit), on ajoute *cache = TRUE* en haut du bloc. Cela permet de
garder le résultat du bloc en mémoire et ne le recalcule que si l’on
modifie le code.

Ce tableau contient : *“reads.in”* qui est le nombre de paires de
lectures avant filtrage, dans le fichier brut. *“reads.out”* est le
nombre de paires qui ont passé le filtrage. Une paire est gardée
seulement si le forward et le reverse respectent tous les critères
c’est-à-dire qu’il ne faut pas de N et pas avoir plus de 2 erreurs
attendues.

## Interprétation

On peut voir dans le tableau que l’on garde pour le premier échantillon
(ERR2174430) environ 71%, pour le deuxième échantillon (ERR2174431)
environ 66%, pour le troisième et quatième (ERR2174432 et ERR2174433)
ont garde environ 68%. Donc après filtrage, on garde environ 65 à 70 %
des lectures.

C’est moins que dans le tutoriel, où environ 90% des lectures passent le
filtrage. C’est logique car on a pu voir que sur les graphiques que les
lectures, surtout les reverse, sont de moins bonne qualité que ceux du
tutoriel.

Mais il reste largement assez de lectures, entre 13 000 et 45 000 par
échantillon. L’article ne garde que les échantillons avec plus de 1 000
lectures au total, on en est très loin. Ce nombre est suffisant pour la
suite de l’analyse.

Ce qui compte, c’est la qualité des lectures conservés. DADA2 préfère
moins de lectures, mais fiables, car les erreurs de séquençage
pourraient créer de fausses ASVs. Mais si je veux garder plus de
lectures, je pourrais assouplir *“maxEE”* surtout pour les reverse (par
exemple *“maxEE = c(2, 5)”*). Les auteurs de l’article utilisaient
d’ailleurs 3 qui est un peu plus permissif.

D’ailleur, les auteurs de l’article gardent 64 % des lectures après le
filtrage qualité et moi environ 65 à 70 % sur les premiers échantillons.
C’est très proche, et même un peu mieux, alors qu’ils utilisaient un
filtre plus permissif (maxEE = 3). Mon filtrage est donc cohérent avec
celui de l’article.

------------------------------------------------------------------------

# **Les taux d’erreur**

``` r
errF <- learnErrors(filtFs, multithread=TRUE)
```

    ## 100929360 total bases in 420539 reads from 14 samples will be used for learning the error rates.

Chaque séquenceur fait des erreurs. Par exemple, il peut lire un A à la
place d’un G. Donc DADA2 doit savoir à quelle fréquence chaque type
d’erreur se produit, selon le score de qualité. C’est ce qui lui
permettra ensuite de distinguer une ASV d’une simple erreur de
séquençage. Comme chaque run de séquençage a ses propres erreurs, DADA2
apprend ce modèle directement sur les données que sont fournies, au lieu
d’utiliser des valeurs toutes faites, c’est pour cela que l’on utilise
*“learnErrors()”*.

## Interprétation

DADA2 apprend un modèle d’erreurs propre à nos données de séquençage, à
partir d’environ 10^8 bases.

La totalité final de bases est 100 929 360 bases. Il y a 420 539
lecture. 100 929 360 ÷ 420 539 = 240 bases par lecture c’est exactement
le *“truncLen”* de 240 pour les forward. Ça confirme que la troncature a
bien fonctionné. DADA2 lit les fichiers filtrés dans l’ordre et s’arrête
quand il a atteint environ 100 millions de bases. Ici, 14 échantillons
ont suffi.

Donc pour les lectures forward, 420 539 lectures de 240 pb, venant de 14
échantillons, ont été utilisés.

Ce modèle permettra ensuite de distinguer les vraies variantes
biologiques des erreurs de séquençage.

``` r
errR <- learnErrors(filtRs, multithread=TRUE)
```

    ## 100351955 total bases in 829355 reads from 32 samples will be used for learning the error rates.

Comme les lectures reverse sont plus courts que les forward, DADA2 a
besoin de plus de lectures (829 355 contre 420 539) et donc de plus
d’échantillons (32 contre 14) pour atteindre ses 100 millions de bases.

100 351 955 / 829 355 = 121 bases par lecture. On retrouve le même
nombre de paires de bases que les paramètres *“truncLen = c(240, 156)”*
et *“trimLeft = c(0, 35)”* car 156 - 35 = 121 bases.

## Interprétation

Pour les lectures reverse, plus courts, DADA2 a utilisé 829 355 reads
venant de 32 échantillons pour atteindre environ 10⁸ bases. Comme pour
les forward, ce modèle d’erreurs est appris sur des échantillons du même
run de séquençage, donc représentatifs de l’ensemble des données.

``` r
plotErrors(errF, nominalQ=TRUE)
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](Article_DADA2_files/figure-gfm/unnamed-chunk-14-1.png)<!-- -->

*“plotErrors()”* permet d’afficher le modèle d’erreurs que DADA2 vient
d’apprendre, pour vérifier qu’il est cohérent avec les données. *“errF”*
est le modèle appris sur les reads forward et *“nominalQ = TRUE”* permet
d’ajouter la ligne rouge des erreurs théoriques, pour comparer.

Il y a 16 petits graphiques, un par type de substitution. Par exemple
A2C signifie sur un A a été lu comme un C, A2G c’est un A qui a été lu
comme un G, etc. Les graphiques A2A, C2C, G2G, et T2T correspondent aux
bases lues correctement.

Dans chaque petit graphique :

- L’axe horizontal donne le score de qualité (Q).
- L’axe vertical donne la fréquence de l’erreur, sur une échelle
  logarithmique.
- Les points gris sont les erreurs réellement observées dans tes
  données.
- La ligne noire est le modèle d’erreurs estimé par DADA2.
- La ligne rouge est le taux d’erreur théorique attendu pour chaque
  score de qualité.

Si le modèle est bon, on attend que la ligne noire suit bien les points
gris. Le modèle colle alors aux vraies erreurs. Aussi que la fréquence
des erreurs diminue quand la qualité augmente donc que la ligne noire
descend de gauche à droite pour les erreurs.

## Interprétation

Le modèle d’erreurs estimé, donc la ligne noire, suit bien les erreurs
observées, les points gris, et la fréquence des erreurs diminue quand le
score de qualité augmente. Dans tous les graphiques, la ligne noire
descend de gauche à droite et on passe d’environ 1 erreur sur 10 à 100
vers Q15, à environ 1 sur 10 000 vers Q35-40.

Pour certaines substitutions (C2T, G2T, T2C), les erreurs observées sont
plus fréquentes que ce que prévoient les scores de qualité théoriques
qui est la ligne rouge. Cela justifie d’apprendre le modèle d’erreurs
directement sur les données fournies. Le modèle est satisfaisant pour la
suite.

``` r
plotErrors(errR, nominalQ=TRUE)
```

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](Article_DADA2_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

------------------------------------------------------------------------

# **Inférence d’échantillon**

``` r
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
```

    ## Sample 1 - 42619 reads in 5509 unique sequences.
    ## Sample 2 - 25377 reads in 3957 unique sequences.
    ## Sample 3 - 39784 reads in 5776 unique sequences.
    ## Sample 4 - 37321 reads in 4877 unique sequences.
    ## Sample 5 - 44648 reads in 5026 unique sequences.
    ## Sample 6 - 13713 reads in 2823 unique sequences.
    ## Sample 7 - 28847 reads in 3659 unique sequences.
    ## Sample 8 - 53674 reads in 6007 unique sequences.
    ## Sample 9 - 35653 reads in 4409 unique sequences.
    ## Sample 10 - 14869 reads in 2685 unique sequences.
    ## Sample 11 - 10088 reads in 2180 unique sequences.
    ## Sample 12 - 35967 reads in 6208 unique sequences.
    ## Sample 13 - 11950 reads in 2321 unique sequences.
    ## Sample 14 - 26029 reads in 4537 unique sequences.
    ## Sample 15 - 15110 reads in 3033 unique sequences.
    ## Sample 16 - 34504 reads in 5127 unique sequences.
    ## Sample 17 - 37439 reads in 8445 unique sequences.
    ## Sample 18 - 38752 reads in 8036 unique sequences.
    ## Sample 19 - 3997 reads in 1149 unique sequences.
    ## Sample 20 - 31048 reads in 5346 unique sequences.
    ## Sample 21 - 29592 reads in 6109 unique sequences.
    ## Sample 22 - 30343 reads in 3835 unique sequences.
    ## Sample 23 - 14292 reads in 2935 unique sequences.
    ## Sample 24 - 22177 reads in 5667 unique sequences.
    ## Sample 25 - 26584 reads in 4770 unique sequences.
    ## Sample 26 - 6164 reads in 1705 unique sequences.
    ## Sample 27 - 20180 reads in 4633 unique sequences.
    ## Sample 28 - 4498 reads in 1339 unique sequences.
    ## Sample 29 - 14652 reads in 3054 unique sequences.
    ## Sample 30 - 22104 reads in 3356 unique sequences.
    ## Sample 31 - 39546 reads in 4273 unique sequences.
    ## Sample 32 - 17834 reads in 3451 unique sequences.
    ## Sample 33 - 3281 reads in 753 unique sequences.
    ## Sample 34 - 12303 reads in 2590 unique sequences.
    ## Sample 35 - 16507 reads in 2576 unique sequences.
    ## Sample 36 - 17540 reads in 3808 unique sequences.
    ## Sample 37 - 4939 reads in 1411 unique sequences.
    ## Sample 38 - 3357 reads in 866 unique sequences.
    ## Sample 39 - 1704 reads in 398 unique sequences.
    ## Sample 40 - 5725 reads in 1554 unique sequences.
    ## Sample 41 - 21332 reads in 4356 unique sequences.
    ## Sample 42 - 25931 reads in 4342 unique sequences.
    ## Sample 43 - 48396 reads in 5474 unique sequences.
    ## Sample 44 - 5289 reads in 1367 unique sequences.
    ## Sample 45 - 23809 reads in 4027 unique sequences.
    ## Sample 46 - 61335 reads in 9316 unique sequences.
    ## Sample 47 - 4012 reads in 748 unique sequences.
    ## Sample 48 - 45885 reads in 5293 unique sequences.
    ## Sample 49 - 44063 reads in 5783 unique sequences.
    ## Sample 50 - 41524 reads in 5526 unique sequences.
    ## Sample 51 - 26677 reads in 6297 unique sequences.
    ## Sample 52 - 43429 reads in 7445 unique sequences.
    ## Sample 53 - 13881 reads in 3242 unique sequences.
    ## Sample 54 - 11081 reads in 2243 unique sequences.
    ## Sample 55 - 40230 reads in 3607 unique sequences.
    ## Sample 56 - 29428 reads in 4350 unique sequences.
    ## Sample 57 - 20411 reads in 4216 unique sequences.
    ## Sample 58 - 22337 reads in 3833 unique sequences.
    ## Sample 59 - 3660 reads in 1193 unique sequences.
    ## Sample 60 - 24 reads in 17 unique sequences.
    ## Sample 61 - 37327 reads in 7515 unique sequences.
    ## Sample 62 - 2364 reads in 633 unique sequences.
    ## Sample 63 - 37818 reads in 5884 unique sequences.
    ## Sample 64 - 38943 reads in 7486 unique sequences.
    ## Sample 65 - 62814 reads in 9857 unique sequences.
    ## Sample 66 - 43526 reads in 7135 unique sequences.
    ## Sample 67 - 33624 reads in 4994 unique sequences.
    ## Sample 68 - 24488 reads in 5623 unique sequences.
    ## Sample 69 - 27081 reads in 7257 unique sequences.
    ## Sample 70 - 38921 reads in 8747 unique sequences.
    ## Sample 71 - 36512 reads in 8080 unique sequences.
    ## Sample 72 - 38951 reads in 7347 unique sequences.
    ## Sample 73 - 37336 reads in 8388 unique sequences.
    ## Sample 74 - 44034 reads in 5313 unique sequences.
    ## Sample 75 - 42557 reads in 4713 unique sequences.
    ## Sample 76 - 2498 reads in 854 unique sequences.
    ## Sample 77 - 40718 reads in 8409 unique sequences.
    ## Sample 78 - 4433 reads in 1222 unique sequences.
    ## Sample 79 - 21582 reads in 3856 unique sequences.
    ## Sample 80 - 39243 reads in 5881 unique sequences.
    ## Sample 81 - 12305 reads in 3095 unique sequences.
    ## Sample 82 - 49967 reads in 7708 unique sequences.
    ## Sample 83 - 11951 reads in 2660 unique sequences.
    ## Sample 84 - 28685 reads in 4203 unique sequences.
    ## Sample 85 - 55134 reads in 8860 unique sequences.
    ## Sample 86 - 33548 reads in 4120 unique sequences.
    ## Sample 87 - 21652 reads in 4583 unique sequences.
    ## Sample 88 - 32059 reads in 4339 unique sequences.
    ## Sample 89 - 38045 reads in 5378 unique sequences.
    ## Sample 90 - 17227 reads in 3624 unique sequences.
    ## Sample 91 - 39819 reads in 4994 unique sequences.
    ## Sample 92 - 37448 reads in 6224 unique sequences.
    ## Sample 93 - 56565 reads in 6920 unique sequences.
    ## Sample 94 - 47549 reads in 4675 unique sequences.
    ## Sample 95 - 54998 reads in 5036 unique sequences.
    ## Sample 96 - 30564 reads in 4801 unique sequences.
    ## Sample 97 - 36 reads in 23 unique sequences.
    ## Sample 98 - 10200 reads in 2711 unique sequences.
    ## Sample 99 - 3203 reads in 904 unique sequences.
    ## Sample 100 - 11327 reads in 3159 unique sequences.
    ## Sample 101 - 4741 reads in 861 unique sequences.
    ## Sample 102 - 28430 reads in 5077 unique sequences.
    ## Sample 103 - 14759 reads in 4247 unique sequences.
    ## Sample 104 - 24143 reads in 3016 unique sequences.
    ## Sample 105 - 12579 reads in 3251 unique sequences.
    ## Sample 106 - 37576 reads in 7033 unique sequences.
    ## Sample 107 - 34396 reads in 4584 unique sequences.
    ## Sample 108 - 22866 reads in 3403 unique sequences.
    ## Sample 109 - 9805 reads in 2376 unique sequences.
    ## Sample 110 - 40726 reads in 8074 unique sequences.
    ## Sample 111 - 9639 reads in 2698 unique sequences.
    ## Sample 112 - 27998 reads in 3840 unique sequences.
    ## Sample 113 - 4891 reads in 1218 unique sequences.
    ## Sample 114 - 21342 reads in 4341 unique sequences.
    ## Sample 115 - 33274 reads in 4085 unique sequences.
    ## Sample 116 - 33259 reads in 5716 unique sequences.
    ## Sample 117 - 59741 reads in 7781 unique sequences.
    ## Sample 118 - 14257 reads in 2565 unique sequences.
    ## Sample 119 - 52899 reads in 5339 unique sequences.
    ## Sample 120 - 41814 reads in 6155 unique sequences.
    ## Sample 121 - 36 reads in 28 unique sequences.
    ## Sample 122 - 9352 reads in 2227 unique sequences.
    ## Sample 123 - 14937 reads in 3497 unique sequences.
    ## Sample 124 - 7789 reads in 1360 unique sequences.
    ## Sample 125 - 39948 reads in 5228 unique sequences.
    ## Sample 126 - 2543 reads in 588 unique sequences.
    ## Sample 127 - 31262 reads in 4858 unique sequences.
    ## Sample 128 - 14729 reads in 1502 unique sequences.
    ## Sample 129 - 32272 reads in 6723 unique sequences.
    ## Sample 130 - 25708 reads in 4322 unique sequences.
    ## Sample 131 - 10353 reads in 1213 unique sequences.
    ## Sample 132 - 26887 reads in 4277 unique sequences.
    ## Sample 133 - 6612 reads in 899 unique sequences.
    ## Sample 134 - 32334 reads in 3878 unique sequences.
    ## Sample 135 - 30198 reads in 6666 unique sequences.
    ## Sample 136 - 13606 reads in 2806 unique sequences.
    ## Sample 137 - 19048 reads in 4394 unique sequences.
    ## Sample 138 - 1672 reads in 467 unique sequences.
    ## Sample 139 - 10872 reads in 1534 unique sequences.
    ## Sample 140 - 58831 reads in 4914 unique sequences.
    ## Sample 141 - 41189 reads in 6907 unique sequences.
    ## Sample 142 - 94 reads in 47 unique sequences.
    ## Sample 143 - 25133 reads in 5233 unique sequences.
    ## Sample 144 - 38567 reads in 5246 unique sequences.
    ## Sample 145 - 2211 reads in 581 unique sequences.
    ## Sample 146 - 43697 reads in 5512 unique sequences.
    ## Sample 147 - 37891 reads in 5200 unique sequences.
    ## Sample 148 - 40187 reads in 4475 unique sequences.
    ## Sample 149 - 20794 reads in 3502 unique sequences.
    ## Sample 150 - 41336 reads in 9323 unique sequences.
    ## Sample 151 - 18710 reads in 4564 unique sequences.
    ## Sample 152 - 43960 reads in 7396 unique sequences.
    ## Sample 153 - 10039 reads in 2552 unique sequences.
    ## Sample 154 - 26344 reads in 5032 unique sequences.
    ## Sample 155 - 9233 reads in 1685 unique sequences.
    ## Sample 156 - 29405 reads in 5290 unique sequences.
    ## Sample 157 - 44352 reads in 3038 unique sequences.
    ## Sample 158 - 50662 reads in 6101 unique sequences.
    ## Sample 159 - 6552 reads in 1742 unique sequences.
    ## Sample 160 - 2689 reads in 726 unique sequences.
    ## Sample 161 - 22872 reads in 3772 unique sequences.
    ## Sample 162 - 2663 reads in 678 unique sequences.
    ## Sample 163 - 32304 reads in 4413 unique sequences.
    ## Sample 164 - 3904 reads in 1022 unique sequences.
    ## Sample 165 - 28376 reads in 5231 unique sequences.
    ## Sample 166 - 16468 reads in 3994 unique sequences.
    ## Sample 167 - 25472 reads in 3789 unique sequences.
    ## Sample 168 - 10326 reads in 2100 unique sequences.
    ## Sample 169 - 63785 reads in 5980 unique sequences.
    ## Sample 170 - 11044 reads in 2916 unique sequences.
    ## Sample 171 - 55616 reads in 8653 unique sequences.
    ## Sample 172 - 7885 reads in 2035 unique sequences.
    ## Sample 173 - 14116 reads in 3435 unique sequences.
    ## Sample 174 - 24670 reads in 5367 unique sequences.
    ## Sample 175 - 47740 reads in 6426 unique sequences.
    ## Sample 176 - 28883 reads in 3432 unique sequences.
    ## Sample 177 - 60058 reads in 7010 unique sequences.
    ## Sample 178 - 7155 reads in 1884 unique sequences.
    ## Sample 179 - 45768 reads in 6535 unique sequences.
    ## Sample 180 - 3205 reads in 947 unique sequences.
    ## Sample 181 - 27669 reads in 5069 unique sequences.
    ## Sample 182 - 55676 reads in 6272 unique sequences.
    ## Sample 183 - 2974 reads in 733 unique sequences.
    ## Sample 184 - 3150 reads in 808 unique sequences.
    ## Sample 185 - 3197 reads in 934 unique sequences.
    ## Sample 186 - 2979 reads in 815 unique sequences.
    ## Sample 187 - 7 reads in 7 unique sequences.
    ## Sample 188 - 3900 reads in 896 unique sequences.
    ## Sample 189 - 12535 reads in 3171 unique sequences.
    ## Sample 190 - 2886 reads in 750 unique sequences.
    ## Sample 191 - 1393 reads in 434 unique sequences.
    ## Sample 192 - 3083 reads in 732 unique sequences.
    ## Sample 193 - 3383 reads in 809 unique sequences.
    ## Sample 194 - 3234 reads in 779 unique sequences.
    ## Sample 195 - 43 reads in 37 unique sequences.
    ## Sample 196 - 21 reads in 19 unique sequences.
    ## Sample 197 - 32 reads in 20 unique sequences.
    ## Sample 198 - 16 reads in 14 unique sequences.
    ## Sample 199 - 2072 reads in 478 unique sequences.
    ## Sample 200 - 797 reads in 201 unique sequences.
    ## Sample 201 - 714 reads in 223 unique sequences.
    ## Sample 202 - 1116 reads in 305 unique sequences.

Cette étape est l’inférence de ASV.

Ici *“dada()”* permet d’exprimer les lectures de chaque échantillon et
décide, pour chaque séquence, s’il s’agit d’une vraie séquence
biologique ou d’une variante créée par une erreur de séquençage.
*“filtFs”* sont les lectures foward filtrés. *“err = errF”* est le
modèle d’erreurs appris juste avant. DADA2 s’en sert pour calculer la
probabilité qu’une séquence soit une erreur à partir d’une séquence plus
abondante. Si cette probabilité est très faible, la séquence est jugée
réelle et devient une ASV.

La première ligne des résultats signifie que les 42619 lectures sont le
nombre de lectures filtrés dans cet échantillon. Ce résultat correspond
au *“reads.out”* du tableau de filtrage. De plus, parmi ces lectures, il
y a 5509 séquences différentes.

## Interprétation

Les séquences uniques représentent environ 10 à 25 % des lectures. Par
exemple 5 509 sur 42 619, soit environ 13 %. Dans le tutoriel, c’est
environ 28 % (1 979 séquences uniques sur 7 113 lectures). Le chiffre
est plus bas pour ces données car les échantillons contiennent beaucoup
plus de lectures donc les mêmes séquences reviennent souvent.

Il y a des différences entre échantillons. L’échantillon 17, par
exemple, a 8 445 séquences uniques pour 37 439 lectures (environ 23 %),
beaucoup plus que les autres. Ça peut venir d’un microbiote un peu plus
diversifié, ou de lectures de moins bonne qualité.

On s’attend à assez peu d’ASVs par échantillon. Les auteurs décrivent un
microbiote peu diversifié, avec environ 31 genres dans le nez et 25 dans
le nasopharynx.

Certaines lignes ont très peu de lectures. Ce sont les contrôles
négatifs.

Donc, pour conclure, la fonction dada() utilise le modèle d’erreurs pour
distinguer les ASVs des séquences créées par des erreurs de séquençage.
Pour chaque échantillon, les lectures identiques sont d’abord regroupés
en séquences uniques. La plupart de ces séquences sont des variantes
dues à des erreurs, que DADA2 rattache à leur séquence d’origine. Cette
méthode permet de distinguer des séquences qui ne diffèrent que d’une
seule base, ce qu’utilisent De Boeck et al. (2017) pour comparer les
ASVs d’un même genre entre le nez et le nasopharynx.

``` r
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
```

    ## Sample 1 - 42619 reads in 5857 unique sequences.
    ## Sample 2 - 25377 reads in 4053 unique sequences.
    ## Sample 3 - 39784 reads in 6239 unique sequences.
    ## Sample 4 - 37321 reads in 5591 unique sequences.
    ## Sample 5 - 44648 reads in 5861 unique sequences.
    ## Sample 6 - 13713 reads in 2279 unique sequences.
    ## Sample 7 - 28847 reads in 3868 unique sequences.
    ## Sample 8 - 53674 reads in 6925 unique sequences.
    ## Sample 9 - 35653 reads in 4343 unique sequences.
    ## Sample 10 - 14869 reads in 2451 unique sequences.
    ## Sample 11 - 10088 reads in 1807 unique sequences.
    ## Sample 12 - 35967 reads in 5998 unique sequences.
    ## Sample 13 - 11950 reads in 2134 unique sequences.
    ## Sample 14 - 26029 reads in 5079 unique sequences.
    ## Sample 15 - 15110 reads in 2548 unique sequences.
    ## Sample 16 - 34504 reads in 5360 unique sequences.
    ## Sample 17 - 37439 reads in 4252 unique sequences.
    ## Sample 18 - 38752 reads in 8262 unique sequences.
    ## Sample 19 - 3997 reads in 1101 unique sequences.
    ## Sample 20 - 31048 reads in 5345 unique sequences.
    ## Sample 21 - 29592 reads in 6430 unique sequences.
    ## Sample 22 - 30343 reads in 4285 unique sequences.
    ## Sample 23 - 14292 reads in 2904 unique sequences.
    ## Sample 24 - 22177 reads in 4318 unique sequences.
    ## Sample 25 - 26584 reads in 5874 unique sequences.
    ## Sample 26 - 6164 reads in 1517 unique sequences.
    ## Sample 27 - 20180 reads in 4898 unique sequences.
    ## Sample 28 - 4498 reads in 1430 unique sequences.
    ## Sample 29 - 14652 reads in 2954 unique sequences.
    ## Sample 30 - 22104 reads in 2959 unique sequences.
    ## Sample 31 - 39546 reads in 5950 unique sequences.
    ## Sample 32 - 17834 reads in 3010 unique sequences.
    ## Sample 33 - 3281 reads in 677 unique sequences.
    ## Sample 34 - 12303 reads in 1226 unique sequences.
    ## Sample 35 - 16507 reads in 2199 unique sequences.
    ## Sample 36 - 17540 reads in 2002 unique sequences.
    ## Sample 37 - 4939 reads in 1231 unique sequences.
    ## Sample 38 - 3357 reads in 714 unique sequences.
    ## Sample 39 - 1704 reads in 407 unique sequences.
    ## Sample 40 - 5725 reads in 1275 unique sequences.
    ## Sample 41 - 21332 reads in 4025 unique sequences.
    ## Sample 42 - 25931 reads in 2398 unique sequences.
    ## Sample 43 - 48396 reads in 6724 unique sequences.
    ## Sample 44 - 5289 reads in 613 unique sequences.
    ## Sample 45 - 23809 reads in 4464 unique sequences.
    ## Sample 46 - 61335 reads in 11046 unique sequences.
    ## Sample 47 - 4012 reads in 742 unique sequences.
    ## Sample 48 - 45885 reads in 6528 unique sequences.
    ## Sample 49 - 44063 reads in 5338 unique sequences.
    ## Sample 50 - 41524 reads in 5898 unique sequences.
    ## Sample 51 - 26677 reads in 6028 unique sequences.
    ## Sample 52 - 43429 reads in 7805 unique sequences.
    ## Sample 53 - 13881 reads in 1967 unique sequences.
    ## Sample 54 - 11081 reads in 3502 unique sequences.
    ## Sample 55 - 40230 reads in 8927 unique sequences.
    ## Sample 56 - 29428 reads in 7691 unique sequences.
    ## Sample 57 - 20411 reads in 2380 unique sequences.
    ## Sample 58 - 22337 reads in 6913 unique sequences.
    ## Sample 59 - 3660 reads in 1037 unique sequences.
    ## Sample 60 - 24 reads in 19 unique sequences.
    ## Sample 61 - 37327 reads in 12406 unique sequences.
    ## Sample 62 - 2364 reads in 958 unique sequences.
    ## Sample 63 - 37818 reads in 9781 unique sequences.
    ## Sample 64 - 38943 reads in 6874 unique sequences.
    ## Sample 65 - 62814 reads in 17347 unique sequences.
    ## Sample 66 - 43526 reads in 8130 unique sequences.
    ## Sample 67 - 33624 reads in 4915 unique sequences.
    ## Sample 68 - 24488 reads in 5043 unique sequences.
    ## Sample 69 - 27081 reads in 5780 unique sequences.
    ## Sample 70 - 38921 reads in 6578 unique sequences.
    ## Sample 71 - 36512 reads in 8464 unique sequences.
    ## Sample 72 - 38951 reads in 5042 unique sequences.
    ## Sample 73 - 37336 reads in 8622 unique sequences.
    ## Sample 74 - 44034 reads in 7182 unique sequences.
    ## Sample 75 - 42557 reads in 6216 unique sequences.
    ## Sample 76 - 2498 reads in 728 unique sequences.
    ## Sample 77 - 40718 reads in 6762 unique sequences.
    ## Sample 78 - 4433 reads in 1191 unique sequences.
    ## Sample 79 - 21582 reads in 4465 unique sequences.
    ## Sample 80 - 39243 reads in 6952 unique sequences.
    ## Sample 81 - 12305 reads in 2499 unique sequences.
    ## Sample 82 - 49967 reads in 7276 unique sequences.
    ## Sample 83 - 11951 reads in 2494 unique sequences.
    ## Sample 84 - 28685 reads in 4086 unique sequences.
    ## Sample 85 - 55134 reads in 6450 unique sequences.
    ## Sample 86 - 33548 reads in 5442 unique sequences.
    ## Sample 87 - 21652 reads in 3764 unique sequences.
    ## Sample 88 - 32059 reads in 4533 unique sequences.
    ## Sample 89 - 38045 reads in 4806 unique sequences.
    ## Sample 90 - 17227 reads in 2618 unique sequences.
    ## Sample 91 - 39819 reads in 5464 unique sequences.
    ## Sample 92 - 37448 reads in 6169 unique sequences.
    ## Sample 93 - 56565 reads in 6830 unique sequences.
    ## Sample 94 - 47549 reads in 5634 unique sequences.
    ## Sample 95 - 54998 reads in 5254 unique sequences.
    ## Sample 96 - 30564 reads in 4763 unique sequences.
    ## Sample 97 - 36 reads in 32 unique sequences.
    ## Sample 98 - 10200 reads in 2012 unique sequences.
    ## Sample 99 - 3203 reads in 882 unique sequences.
    ## Sample 100 - 11327 reads in 3119 unique sequences.
    ## Sample 101 - 4741 reads in 943 unique sequences.
    ## Sample 102 - 28430 reads in 4865 unique sequences.
    ## Sample 103 - 14759 reads in 4099 unique sequences.
    ## Sample 104 - 24143 reads in 3859 unique sequences.
    ## Sample 105 - 12579 reads in 3034 unique sequences.
    ## Sample 106 - 37576 reads in 6883 unique sequences.
    ## Sample 107 - 34396 reads in 4747 unique sequences.
    ## Sample 108 - 22866 reads in 2944 unique sequences.
    ## Sample 109 - 9805 reads in 2364 unique sequences.
    ## Sample 110 - 40726 reads in 6865 unique sequences.
    ## Sample 111 - 9639 reads in 926 unique sequences.
    ## Sample 112 - 27998 reads in 3583 unique sequences.
    ## Sample 113 - 4891 reads in 986 unique sequences.
    ## Sample 114 - 21342 reads in 3769 unique sequences.
    ## Sample 115 - 33274 reads in 3908 unique sequences.
    ## Sample 116 - 33259 reads in 4450 unique sequences.
    ## Sample 117 - 59741 reads in 8181 unique sequences.
    ## Sample 118 - 14257 reads in 1836 unique sequences.
    ## Sample 119 - 52899 reads in 6213 unique sequences.
    ## Sample 120 - 41814 reads in 4791 unique sequences.
    ## Sample 121 - 36 reads in 32 unique sequences.
    ## Sample 122 - 9352 reads in 926 unique sequences.
    ## Sample 123 - 14937 reads in 3004 unique sequences.
    ## Sample 124 - 7789 reads in 1745 unique sequences.
    ## Sample 125 - 39948 reads in 6211 unique sequences.
    ## Sample 126 - 2543 reads in 564 unique sequences.
    ## Sample 127 - 31262 reads in 5484 unique sequences.
    ## Sample 128 - 14729 reads in 2314 unique sequences.
    ## Sample 129 - 32272 reads in 4436 unique sequences.
    ## Sample 130 - 25708 reads in 5927 unique sequences.
    ## Sample 131 - 10353 reads in 1370 unique sequences.
    ## Sample 132 - 26887 reads in 4521 unique sequences.
    ## Sample 133 - 6612 reads in 1094 unique sequences.
    ## Sample 134 - 32334 reads in 5573 unique sequences.
    ## Sample 135 - 30198 reads in 2227 unique sequences.
    ## Sample 136 - 13606 reads in 2091 unique sequences.
    ## Sample 137 - 19048 reads in 1821 unique sequences.
    ## Sample 138 - 1672 reads in 455 unique sequences.
    ## Sample 139 - 10872 reads in 1752 unique sequences.
    ## Sample 140 - 58831 reads in 7066 unique sequences.
    ## Sample 141 - 41189 reads in 5079 unique sequences.
    ## Sample 142 - 94 reads in 58 unique sequences.
    ## Sample 143 - 25133 reads in 6677 unique sequences.
    ## Sample 144 - 38567 reads in 6082 unique sequences.
    ## Sample 145 - 2211 reads in 556 unique sequences.
    ## Sample 146 - 43697 reads in 8114 unique sequences.
    ## Sample 147 - 37891 reads in 5073 unique sequences.
    ## Sample 148 - 40187 reads in 5509 unique sequences.
    ## Sample 149 - 20794 reads in 3643 unique sequences.
    ## Sample 150 - 41336 reads in 9876 unique sequences.
    ## Sample 151 - 18710 reads in 1918 unique sequences.
    ## Sample 152 - 43960 reads in 8260 unique sequences.
    ## Sample 153 - 10039 reads in 2434 unique sequences.
    ## Sample 154 - 26344 reads in 5498 unique sequences.
    ## Sample 155 - 9233 reads in 1456 unique sequences.
    ## Sample 156 - 29405 reads in 4348 unique sequences.
    ## Sample 157 - 44352 reads in 5114 unique sequences.
    ## Sample 158 - 50662 reads in 6805 unique sequences.
    ## Sample 159 - 6552 reads in 1591 unique sequences.
    ## Sample 160 - 2689 reads in 643 unique sequences.
    ## Sample 161 - 22872 reads in 3378 unique sequences.
    ## Sample 162 - 2663 reads in 661 unique sequences.
    ## Sample 163 - 32304 reads in 4780 unique sequences.
    ## Sample 164 - 3904 reads in 740 unique sequences.
    ## Sample 165 - 28376 reads in 4345 unique sequences.
    ## Sample 166 - 16468 reads in 3833 unique sequences.
    ## Sample 167 - 25472 reads in 3919 unique sequences.
    ## Sample 168 - 10326 reads in 2156 unique sequences.
    ## Sample 169 - 63785 reads in 6886 unique sequences.
    ## Sample 170 - 11044 reads in 1951 unique sequences.
    ## Sample 171 - 55616 reads in 8728 unique sequences.
    ## Sample 172 - 7885 reads in 1854 unique sequences.
    ## Sample 173 - 14116 reads in 3030 unique sequences.
    ## Sample 174 - 24670 reads in 4758 unique sequences.
    ## Sample 175 - 47740 reads in 6242 unique sequences.
    ## Sample 176 - 28883 reads in 4656 unique sequences.
    ## Sample 177 - 60058 reads in 8047 unique sequences.
    ## Sample 178 - 7155 reads in 1935 unique sequences.
    ## Sample 179 - 45768 reads in 7848 unique sequences.
    ## Sample 180 - 3205 reads in 828 unique sequences.
    ## Sample 181 - 27669 reads in 5245 unique sequences.
    ## Sample 182 - 55676 reads in 6526 unique sequences.
    ## Sample 183 - 2974 reads in 652 unique sequences.
    ## Sample 184 - 3150 reads in 674 unique sequences.
    ## Sample 185 - 3197 reads in 726 unique sequences.
    ## Sample 186 - 2979 reads in 677 unique sequences.
    ## Sample 187 - 7 reads in 7 unique sequences.
    ## Sample 188 - 3900 reads in 738 unique sequences.
    ## Sample 189 - 12535 reads in 2103 unique sequences.
    ## Sample 190 - 2886 reads in 599 unique sequences.
    ## Sample 191 - 1393 reads in 314 unique sequences.
    ## Sample 192 - 3083 reads in 584 unique sequences.
    ## Sample 193 - 3383 reads in 585 unique sequences.
    ## Sample 194 - 3234 reads in 638 unique sequences.
    ## Sample 195 - 43 reads in 42 unique sequences.
    ## Sample 196 - 21 reads in 20 unique sequences.
    ## Sample 197 - 32 reads in 29 unique sequences.
    ## Sample 198 - 16 reads in 14 unique sequences.
    ## Sample 199 - 2072 reads in 377 unique sequences.
    ## Sample 200 - 797 reads in 146 unique sequences.
    ## Sample 201 - 714 reads in 178 unique sequences.
    ## Sample 202 - 1116 reads in 236 unique sequences.

C’est la même étape que pour les forward, mais appliquée aux lectures
reverse, avec leur propre modèle d’erreurs (errR). On utilise un modèle
séparé car les reverse ont un profil d’erreurs différent. On a vu sur
les graphiques de qualité qu’ils sont de moins bonne qualité.

## Interprétation

Le nombre de lecture est identique à celui des forward. Par exemple,
pour l’échantillon 1 on a 42619. Si le forward ou le reverse est
mauvais, les deux sont retirés. Chaque lectures forward a donc toujours
son partenaire reverse, ce qui est indispensable pour la fusion à
l’étape suivante.

Le nombre de séquences uniques diffère un peu de celui des forward. Par
exemple, pour l’échantillon 1, on a pour le forward 5509 séquences
uniques alors que pour le reverse on a 5857 séquences uniques. Ou encore
plus marquant, pour l’échantillon 8, on a pour le forward 6007 séquences
uniques alors que pour le reverse on a 6925 séquences uniques.

Ces changements de séquences uniques peuvent être dû à plusieurs effets,
tel que le faite que les reverse sont de moins bonne qualité, donc ils
contiennent plus d’erreurs. Une erreur crée une nouvelle séquence
unique, d’où un peu plus de séquences uniques pour la plupart des
échantillons. Mais, les reverses ont moins de bases 121 contre 240 donc
leurs séquences uniques peuvent être plud courts comme l’échantillon 17.
Moins de bases, c’est moins de positions où une erreur peut apparaître,
d’où parfois moins de séquences uniques.

Donc, pour conclure, l’inférence des ASVs est répétée sur les lectures
reverse, avec leur propre modèle d’erreurs. Le nombre de lectures par
échantillon est identique à celui des forward, car le filtrage élimine
les lectures par paire. Le nombre de séquences uniques diffère un peu
car les reverse, de moins bonne qualité, contiennent plus d’erreurs,
mais étant plus courts, ils offrent aussi moins de positions où une
erreur peut apparaître.

``` r
dadaFs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 49 sequence variants were inferred from 5509 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

*“dadaFs”* est une liste avec un résultat par échantillon. Le
*\[\[1\]\]* permet de prendre le premier élément, donc le résultat du
premier échantillon.

Pour le premier échantillon, DADA2 a trouvé 49 ASVs (de vraies séquences
biologiques) à partir des 5 509 séquences uniques. Les 5 460 autres ont
été identifiées comme des erreurs de séquençage. Sans cette correction,
on aurait cru qu’il y avait 5 509 bactéries différentes dans
l’échantillon, alors qu’il y en a en réalité 49.

*“OMEGA_A”*, *“OMEGA_C”* et *“BAND_SIZE”* sont les paramètres par défaut
de DADA2.

- *“OMEGA_A”* est le seuil pour décider qu’une séquence est une vraie
  ASV. Une séquence n’est gardée que si la probabilité qu’elle soit une
  simple erreur est inférieure à 10^-40. Ça évite de créer de fausses
  ASVs.
- *“OMEGA_C”* est le seuil pour décider si une lecture peut être
  corrigé, c’est-à-dire rattaché à une ASV.
- *“BAND_SIZE”* limite le nombre d’insertions ou de délétions (16) que
  DADA2 accepte quand il aligne deux séquences pour les comparer.

## Interprétation

Dans le tutoriel, le premier échantillon donne 128 ASVs à partir de 1
979 séquences uniques. Le premier échantillon de l’article en a 49,
alors qu’il a beaucoup plus de lectures. L’échantillon de l’article est
donc moins diversifié.

Ce résultat est cohérent avec l’article. Premièrement, il faut noter que
le tutoriel analyse des selles de souris. L’intestin est un milieu très
riche en bactéries, d’où beaucoup d’ASVs. C’est pour cela la grande
différence. De plus l’échantillon de l’article, vient du nasopharynx.
Les auteurs décrivent un microbiote peu riche et inégalement réparti,
avec environ 25 genres observés dans le nasopharynx. Donc 49 ASVs pour
environ 25 genres, c’est cohérant car un même genre peut contenir
plusieurs ASVs.

Donc, pour conclure, le premier échantillon (nasopharynx), DADA2 a
identifié 49 ASVs à partir de 5 509 séquences uniques. Les autres
séquences ont été considérées comme des erreurs de séquençage et
rattachées à leur ASV d’origine. Ce nombre est bien plus faible que dans
le tutoriel (128 ASVs dans des selles de souris), ce qui est cohérent
avec la faible diversité du microbiote nasopharyngé décrite par De Boeck
et al. (2017), environ 25 genres.

``` r
dadaRs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 34 sequence variants were inferred from 5857 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

Pour le même échantillon, DADA2 identifie 34 ASVs à partir des lectures
reverse, contre 49 pour les forward. Cette différence s’explique par la
longueur des lectures reverse après filtrage (121 pb contre 240 pb). Ils
couvrent une plus petite partie de la région V4 et ne permettent donc
pas de distinguer toutes les variantes. Les ASVs finales seront définies
après la fusion des lectures forward et reverse.

------------------------------------------------------------------------

# **Fusionner les lectures appariées**

``` r
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
```

    ## 42292 paired-reads (in 35 unique pairings) successfully merged out of 42479 (in 66 pairings) input.

    ## 25155 paired-reads (in 54 unique pairings) successfully merged out of 25254 (in 82 pairings) input.

    ## 39255 paired-reads (in 190 unique pairings) successfully merged out of 39518 (in 247 pairings) input.

    ## 36708 paired-reads (in 115 unique pairings) successfully merged out of 37111 (in 179 pairings) input.

    ## 44002 paired-reads (in 149 unique pairings) successfully merged out of 44383 (in 207 pairings) input.

    ## 13603 paired-reads (in 44 unique pairings) successfully merged out of 13621 (in 51 pairings) input.

    ## 28676 paired-reads (in 57 unique pairings) successfully merged out of 28725 (in 76 pairings) input.

    ## 53175 paired-reads (in 99 unique pairings) successfully merged out of 53425 (in 157 pairings) input.

    ## 35404 paired-reads (in 47 unique pairings) successfully merged out of 35497 (in 69 pairings) input.

    ## 14734 paired-reads (in 44 unique pairings) successfully merged out of 14816 (in 54 pairings) input.

    ## 9973 paired-reads (in 64 unique pairings) successfully merged out of 10035 (in 83 pairings) input.

    ## 35443 paired-reads (in 124 unique pairings) successfully merged out of 35661 (in 179 pairings) input.

    ## 11784 paired-reads (in 70 unique pairings) successfully merged out of 11905 (in 91 pairings) input.

    ## 25465 paired-reads (in 157 unique pairings) successfully merged out of 25776 (in 220 pairings) input.

    ## 14995 paired-reads (in 50 unique pairings) successfully merged out of 15021 (in 63 pairings) input.

    ## 34205 paired-reads (in 85 unique pairings) successfully merged out of 34360 (in 114 pairings) input.

    ## 35827 paired-reads (in 69 unique pairings) successfully merged out of 37295 (in 109 pairings) input.

    ## 38059 paired-reads (in 265 unique pairings) successfully merged out of 38460 (in 372 pairings) input.

    ## 3782 paired-reads (in 66 unique pairings) successfully merged out of 3901 (in 90 pairings) input.

    ## 30296 paired-reads (in 145 unique pairings) successfully merged out of 30647 (in 224 pairings) input.

    ## 29151 paired-reads (in 121 unique pairings) successfully merged out of 29310 (in 171 pairings) input.

    ## 30263 paired-reads (in 25 unique pairings) successfully merged out of 30276 (in 31 pairings) input.

    ## 14160 paired-reads (in 68 unique pairings) successfully merged out of 14211 (in 85 pairings) input.

    ## 21798 paired-reads (in 143 unique pairings) successfully merged out of 22047 (in 196 pairings) input.

    ## 25927 paired-reads (in 116 unique pairings) successfully merged out of 26251 (in 201 pairings) input.

    ## 5953 paired-reads (in 86 unique pairings) successfully merged out of 6057 (in 110 pairings) input.

    ## 19545 paired-reads (in 232 unique pairings) successfully merged out of 19890 (in 305 pairings) input.

    ## 4365 paired-reads (in 80 unique pairings) successfully merged out of 4438 (in 102 pairings) input.

    ## 14406 paired-reads (in 67 unique pairings) successfully merged out of 14528 (in 89 pairings) input.

    ## 21910 paired-reads (in 77 unique pairings) successfully merged out of 21994 (in 97 pairings) input.

    ## 39245 paired-reads (in 77 unique pairings) successfully merged out of 39380 (in 114 pairings) input.

    ## 17514 paired-reads (in 133 unique pairings) successfully merged out of 17726 (in 178 pairings) input.

    ## 3200 paired-reads (in 31 unique pairings) successfully merged out of 3247 (in 39 pairings) input.

    ## 12217 paired-reads (in 38 unique pairings) successfully merged out of 12249 (in 43 pairings) input.

    ## 16301 paired-reads (in 41 unique pairings) successfully merged out of 16429 (in 56 pairings) input.

    ## 15944 paired-reads (in 74 unique pairings) successfully merged out of 17467 (in 98 pairings) input.

    ## 4811 paired-reads (in 66 unique pairings) successfully merged out of 4865 (in 82 pairings) input.

    ## 3277 paired-reads (in 29 unique pairings) successfully merged out of 3291 (in 38 pairings) input.

    ## 1632 paired-reads (in 23 unique pairings) successfully merged out of 1656 (in 31 pairings) input.

    ## 5604 paired-reads (in 77 unique pairings) successfully merged out of 5663 (in 99 pairings) input.

    ## 20845 paired-reads (in 151 unique pairings) successfully merged out of 21084 (in 212 pairings) input.

    ## 25770 paired-reads (in 22 unique pairings) successfully merged out of 25846 (in 38 pairings) input.

    ## 47889 paired-reads (in 120 unique pairings) successfully merged out of 48077 (in 190 pairings) input.

    ## 5134 paired-reads (in 32 unique pairings) successfully merged out of 5163 (in 39 pairings) input.

    ## 23483 paired-reads (in 155 unique pairings) successfully merged out of 23636 (in 183 pairings) input.

    ## 60705 paired-reads (in 93 unique pairings) successfully merged out of 60966 (in 169 pairings) input.

    ## 3937 paired-reads (in 34 unique pairings) successfully merged out of 3971 (in 43 pairings) input.

    ## 45458 paired-reads (in 48 unique pairings) successfully merged out of 45677 (in 84 pairings) input.

    ## 43753 paired-reads (in 31 unique pairings) successfully merged out of 43951 (in 46 pairings) input.

    ## 40611 paired-reads (in 105 unique pairings) successfully merged out of 41344 (in 151 pairings) input.

    ## 25702 paired-reads (in 126 unique pairings) successfully merged out of 26096 (in 209 pairings) input.

    ## 42121 paired-reads (in 218 unique pairings) successfully merged out of 42925 (in 335 pairings) input.

    ## 13725 paired-reads (in 51 unique pairings) successfully merged out of 13794 (in 62 pairings) input.

    ## 10627 paired-reads (in 76 unique pairings) successfully merged out of 10978 (in 123 pairings) input.

    ## 39735 paired-reads (in 85 unique pairings) successfully merged out of 40003 (in 138 pairings) input.

    ## 28585 paired-reads (in 101 unique pairings) successfully merged out of 29162 (in 174 pairings) input.

    ## 18859 paired-reads (in 45 unique pairings) successfully merged out of 20318 (in 59 pairings) input.

    ## 21811 paired-reads (in 108 unique pairings) successfully merged out of 22082 (in 176 pairings) input.

    ## 3489 paired-reads (in 65 unique pairings) successfully merged out of 3575 (in 86 pairings) input.

    ## 10 paired-reads (in 1 unique pairings) successfully merged out of 10 (in 1 pairings) input.

    ## 35856 paired-reads (in 229 unique pairings) successfully merged out of 36746 (in 400 pairings) input.

    ## 2259 paired-reads (in 43 unique pairings) successfully merged out of 2299 (in 56 pairings) input.

    ## 37194 paired-reads (in 90 unique pairings) successfully merged out of 37552 (in 146 pairings) input.

    ## 38442 paired-reads (in 159 unique pairings) successfully merged out of 38739 (in 224 pairings) input.

    ## 60822 paired-reads (in 204 unique pairings) successfully merged out of 61878 (in 510 pairings) input.

    ## 41486 paired-reads (in 129 unique pairings) successfully merged out of 43280 (in 166 pairings) input.

    ## 33219 paired-reads (in 143 unique pairings) successfully merged out of 33444 (in 192 pairings) input.

    ## 23129 paired-reads (in 183 unique pairings) successfully merged out of 24189 (in 236 pairings) input.

    ## 25361 paired-reads (in 202 unique pairings) successfully merged out of 26325 (in 471 pairings) input.

    ## 38169 paired-reads (in 222 unique pairings) successfully merged out of 38609 (in 313 pairings) input.

    ## 35572 paired-reads (in 174 unique pairings) successfully merged out of 36054 (in 299 pairings) input.

    ## 38561 paired-reads (in 115 unique pairings) successfully merged out of 38739 (in 165 pairings) input.

    ## 36346 paired-reads (in 297 unique pairings) successfully merged out of 36920 (in 457 pairings) input.

    ## 43608 paired-reads (in 64 unique pairings) successfully merged out of 43926 (in 96 pairings) input.

    ## 42039 paired-reads (in 63 unique pairings) successfully merged out of 42289 (in 106 pairings) input.

    ## 2191 paired-reads (in 51 unique pairings) successfully merged out of 2337 (in 76 pairings) input.

    ## 39939 paired-reads (in 163 unique pairings) successfully merged out of 40419 (in 275 pairings) input.

    ## 4182 paired-reads (in 69 unique pairings) successfully merged out of 4347 (in 103 pairings) input.

    ## 21088 paired-reads (in 151 unique pairings) successfully merged out of 21445 (in 214 pairings) input.

    ## 38885 paired-reads (in 61 unique pairings) successfully merged out of 39037 (in 89 pairings) input.

    ## 12176 paired-reads (in 76 unique pairings) successfully merged out of 12254 (in 104 pairings) input.

    ## 49270 paired-reads (in 154 unique pairings) successfully merged out of 49603 (in 244 pairings) input.

    ## 11762 paired-reads (in 100 unique pairings) successfully merged out of 11878 (in 127 pairings) input.

    ## 28170 paired-reads (in 74 unique pairings) successfully merged out of 28442 (in 114 pairings) input.

    ## 54574 paired-reads (in 106 unique pairings) successfully merged out of 54847 (in 212 pairings) input.

    ## 33236 paired-reads (in 57 unique pairings) successfully merged out of 33404 (in 101 pairings) input.

    ## 21301 paired-reads (in 117 unique pairings) successfully merged out of 21507 (in 162 pairings) input.

    ## 31801 paired-reads (in 83 unique pairings) successfully merged out of 31939 (in 115 pairings) input.

    ## 37832 paired-reads (in 38 unique pairings) successfully merged out of 37872 (in 52 pairings) input.

    ## 16977 paired-reads (in 103 unique pairings) successfully merged out of 17111 (in 133 pairings) input.

    ## 39688 paired-reads (in 19 unique pairings) successfully merged out of 39722 (in 30 pairings) input.

    ## 36689 paired-reads (in 121 unique pairings) successfully merged out of 37050 (in 195 pairings) input.

    ## 56072 paired-reads (in 77 unique pairings) successfully merged out of 56307 (in 113 pairings) input.

    ## 47295 paired-reads (in 45 unique pairings) successfully merged out of 47364 (in 66 pairings) input.

    ## 54748 paired-reads (in 52 unique pairings) successfully merged out of 54850 (in 80 pairings) input.

    ## 30300 paired-reads (in 69 unique pairings) successfully merged out of 30476 (in 94 pairings) input.

    ## 11 paired-reads (in 1 unique pairings) successfully merged out of 11 (in 1 pairings) input.

    ## 10021 paired-reads (in 65 unique pairings) successfully merged out of 10142 (in 80 pairings) input.

    ## 3004 paired-reads (in 64 unique pairings) successfully merged out of 3130 (in 78 pairings) input.

    ## 10997 paired-reads (in 173 unique pairings) successfully merged out of 11199 (in 227 pairings) input.

    ## 4639 paired-reads (in 29 unique pairings) successfully merged out of 4692 (in 38 pairings) input.

    ## 28007 paired-reads (in 167 unique pairings) successfully merged out of 28293 (in 220 pairings) input.

    ## 14312 paired-reads (in 172 unique pairings) successfully merged out of 14565 (in 217 pairings) input.

    ## 23744 paired-reads (in 72 unique pairings) successfully merged out of 23934 (in 113 pairings) input.

    ## 12397 paired-reads (in 84 unique pairings) successfully merged out of 12495 (in 104 pairings) input.

    ## 37059 paired-reads (in 211 unique pairings) successfully merged out of 37422 (in 274 pairings) input.

    ## 34162 paired-reads (in 47 unique pairings) successfully merged out of 34292 (in 68 pairings) input.

    ## 22627 paired-reads (in 48 unique pairings) successfully merged out of 22717 (in 69 pairings) input.

    ## 9674 paired-reads (in 71 unique pairings) successfully merged out of 9737 (in 87 pairings) input.

    ## 40277 paired-reads (in 161 unique pairings) successfully merged out of 40518 (in 213 pairings) input.

    ## 9459 paired-reads (in 44 unique pairings) successfully merged out of 9545 (in 61 pairings) input.

    ## 27774 paired-reads (in 64 unique pairings) successfully merged out of 27866 (in 86 pairings) input.

    ## 4802 paired-reads (in 52 unique pairings) successfully merged out of 4855 (in 61 pairings) input.

    ## 21092 paired-reads (in 113 unique pairings) successfully merged out of 21213 (in 152 pairings) input.

    ## 33109 paired-reads (in 27 unique pairings) successfully merged out of 33181 (in 44 pairings) input.

    ## 32972 paired-reads (in 88 unique pairings) successfully merged out of 33173 (in 118 pairings) input.

    ## 59125 paired-reads (in 94 unique pairings) successfully merged out of 59493 (in 157 pairings) input.

    ## 14181 paired-reads (in 30 unique pairings) successfully merged out of 14227 (in 43 pairings) input.

    ## 52737 paired-reads (in 34 unique pairings) successfully merged out of 52782 (in 50 pairings) input.

    ## 41345 paired-reads (in 135 unique pairings) successfully merged out of 41574 (in 183 pairings) input.

    ## 14 paired-reads (in 2 unique pairings) successfully merged out of 14 (in 2 pairings) input.

    ## 9172 paired-reads (in 38 unique pairings) successfully merged out of 9288 (in 54 pairings) input.

    ## 14642 paired-reads (in 102 unique pairings) successfully merged out of 14814 (in 132 pairings) input.

    ## 7658 paired-reads (in 43 unique pairings) successfully merged out of 7735 (in 56 pairings) input.

    ## 39531 paired-reads (in 75 unique pairings) successfully merged out of 39730 (in 115 pairings) input.

    ## 2490 paired-reads (in 22 unique pairings) successfully merged out of 2505 (in 30 pairings) input.

    ## 30851 paired-reads (in 67 unique pairings) successfully merged out of 31031 (in 104 pairings) input.

    ## 14640 paired-reads (in 17 unique pairings) successfully merged out of 14658 (in 21 pairings) input.

    ## 31871 paired-reads (in 123 unique pairings) successfully merged out of 32102 (in 177 pairings) input.

    ## 25415 paired-reads (in 92 unique pairings) successfully merged out of 25553 (in 118 pairings) input.

    ## 10282 paired-reads (in 43 unique pairings) successfully merged out of 10292 (in 50 pairings) input.

    ## 26478 paired-reads (in 115 unique pairings) successfully merged out of 26706 (in 150 pairings) input.

    ## 6560 paired-reads (in 42 unique pairings) successfully merged out of 6576 (in 47 pairings) input.

    ## 31714 paired-reads (in 139 unique pairings) successfully merged out of 32093 (in 210 pairings) input.

    ## 28340 paired-reads (in 54 unique pairings) successfully merged out of 30128 (in 77 pairings) input.

    ## 13429 paired-reads (in 80 unique pairings) successfully merged out of 13532 (in 97 pairings) input.

    ## 18796 paired-reads (in 44 unique pairings) successfully merged out of 18991 (in 59 pairings) input.

    ## 1649 paired-reads (in 29 unique pairings) successfully merged out of 1657 (in 31 pairings) input.

    ## 10800 paired-reads (in 33 unique pairings) successfully merged out of 10829 (in 41 pairings) input.

    ## 58647 paired-reads (in 19 unique pairings) successfully merged out of 58719 (in 33 pairings) input.

    ## 40696 paired-reads (in 98 unique pairings) successfully merged out of 40918 (in 164 pairings) input.

    ## 69 paired-reads (in 5 unique pairings) successfully merged out of 69 (in 5 pairings) input.

    ## 24595 paired-reads (in 112 unique pairings) successfully merged out of 24880 (in 174 pairings) input.

    ## 38360 paired-reads (in 70 unique pairings) successfully merged out of 38452 (in 92 pairings) input.

    ## 2079 paired-reads (in 33 unique pairings) successfully merged out of 2128 (in 47 pairings) input.

    ## 43197 paired-reads (in 55 unique pairings) successfully merged out of 43440 (in 91 pairings) input.

    ## 37750 paired-reads (in 53 unique pairings) successfully merged out of 37813 (in 65 pairings) input.

    ## 40000 paired-reads (in 43 unique pairings) successfully merged out of 40049 (in 62 pairings) input.

    ## 20060 paired-reads (in 96 unique pairings) successfully merged out of 20436 (in 187 pairings) input.

    ## 38333 paired-reads (in 266 unique pairings) successfully merged out of 39933 (in 712 pairings) input.

    ## 18355 paired-reads (in 82 unique pairings) successfully merged out of 18552 (in 130 pairings) input.

    ## 43075 paired-reads (in 197 unique pairings) successfully merged out of 43577 (in 318 pairings) input.

    ## 9866 paired-reads (in 92 unique pairings) successfully merged out of 9955 (in 113 pairings) input.

    ## 25700 paired-reads (in 103 unique pairings) successfully merged out of 26067 (in 174 pairings) input.

    ## 9167 paired-reads (in 37 unique pairings) successfully merged out of 9184 (in 42 pairings) input.

    ## 28890 paired-reads (in 95 unique pairings) successfully merged out of 29183 (in 155 pairings) input.

    ## 44237 paired-reads (in 8 unique pairings) successfully merged out of 44285 (in 15 pairings) input.

    ## 50284 paired-reads (in 82 unique pairings) successfully merged out of 50453 (in 126 pairings) input.

    ## 6327 paired-reads (in 105 unique pairings) successfully merged out of 6470 (in 128 pairings) input.

    ## 2621 paired-reads (in 48 unique pairings) successfully merged out of 2636 (in 54 pairings) input.

    ## 22617 paired-reads (in 89 unique pairings) successfully merged out of 22746 (in 117 pairings) input.

    ## 2576 paired-reads (in 43 unique pairings) successfully merged out of 2640 (in 52 pairings) input.

    ## 31956 paired-reads (in 105 unique pairings) successfully merged out of 32135 (in 145 pairings) input.

    ## 3788 paired-reads (in 35 unique pairings) successfully merged out of 3865 (in 44 pairings) input.

    ## 27818 paired-reads (in 162 unique pairings) successfully merged out of 28097 (in 239 pairings) input.

    ## 16127 paired-reads (in 154 unique pairings) successfully merged out of 16304 (in 199 pairings) input.

    ## 25166 paired-reads (in 107 unique pairings) successfully merged out of 25327 (in 143 pairings) input.

    ## 10139 paired-reads (in 76 unique pairings) successfully merged out of 10267 (in 98 pairings) input.

    ## 63220 paired-reads (in 147 unique pairings) successfully merged out of 63510 (in 211 pairings) input.

    ## 10833 paired-reads (in 67 unique pairings) successfully merged out of 10974 (in 94 pairings) input.

    ## 54806 paired-reads (in 201 unique pairings) successfully merged out of 55228 (in 289 pairings) input.

    ## 7732 paired-reads (in 89 unique pairings) successfully merged out of 7836 (in 116 pairings) input.

    ## 13642 paired-reads (in 127 unique pairings) successfully merged out of 13960 (in 174 pairings) input.

    ## 24357 paired-reads (in 133 unique pairings) successfully merged out of 24505 (in 173 pairings) input.

    ## 47461 paired-reads (in 89 unique pairings) successfully merged out of 47633 (in 115 pairings) input.

    ## 28500 paired-reads (in 50 unique pairings) successfully merged out of 28772 (in 79 pairings) input.

    ## 58890 paired-reads (in 112 unique pairings) successfully merged out of 59680 (in 180 pairings) input.

    ## 6936 paired-reads (in 76 unique pairings) successfully merged out of 7048 (in 92 pairings) input.

    ## 45401 paired-reads (in 59 unique pairings) successfully merged out of 45587 (in 93 pairings) input.

    ## 3143 paired-reads (in 62 unique pairings) successfully merged out of 3171 (in 73 pairings) input.

    ## 27390 paired-reads (in 79 unique pairings) successfully merged out of 27497 (in 106 pairings) input.

    ## 55320 paired-reads (in 60 unique pairings) successfully merged out of 55519 (in 122 pairings) input.

    ## 2859 paired-reads (in 18 unique pairings) successfully merged out of 2936 (in 26 pairings) input.

    ## 3103 paired-reads (in 15 unique pairings) successfully merged out of 3125 (in 18 pairings) input.

    ## 3078 paired-reads (in 47 unique pairings) successfully merged out of 3139 (in 61 pairings) input.

    ## 2928 paired-reads (in 48 unique pairings) successfully merged out of 2955 (in 58 pairings) input.

    ## No paired-reads (in ZERO unique pairings) successfully merged out of 7 pairings) input.

    ## 3821 paired-reads (in 28 unique pairings) successfully merged out of 3861 (in 35 pairings) input.

    ## 12420 paired-reads (in 77 unique pairings) successfully merged out of 12491 (in 99 pairings) input.

    ## 2831 paired-reads (in 31 unique pairings) successfully merged out of 2858 (in 38 pairings) input.

    ## 1361 paired-reads (in 19 unique pairings) successfully merged out of 1363 (in 20 pairings) input.

    ## 3064 paired-reads (in 25 unique pairings) successfully merged out of 3072 (in 28 pairings) input.

    ## 3243 paired-reads (in 16 unique pairings) successfully merged out of 3364 (in 28 pairings) input.

    ## 3157 paired-reads (in 27 unique pairings) successfully merged out of 3190 (in 34 pairings) input.

    ## 5 paired-reads (in 1 unique pairings) successfully merged out of 8 (in 2 pairings) input.

    ## 8 paired-reads (in 1 unique pairings) successfully merged out of 8 (in 1 pairings) input.

    ## 9 paired-reads (in 1 unique pairings) successfully merged out of 9 (in 1 pairings) input.

    ## 7 paired-reads (in 1 unique pairings) successfully merged out of 7 (in 1 pairings) input.

    ## 2038 paired-reads (in 5 unique pairings) successfully merged out of 2043 (in 7 pairings) input.

    ## 786 paired-reads (in 4 unique pairings) successfully merged out of 788 (in 5 pairings) input.

    ## 670 paired-reads (in 8 unique pairings) successfully merged out of 703 (in 12 pairings) input.

    ## 1077 paired-reads (in 8 unique pairings) successfully merged out of 1107 (in 12 pairings) input.

``` r
head(mergers[[1]])
```

    ##                                                                                                                                                                                                                                           sequence
    ## 1 TACGTAGGGTGCGAGCGTTGTCCGGAATTACTGGGCGTAAAGGGCTCGTAGGTGGTTTGTCGCGTCGTCTGTGAAATTCTGGGGCTTAACTCCGGGCGTGCAGGCGATACGGGCATAACTTGAGTGCTGTAGGGGTAACTGGAATTCCTGGTGTAGCGGTGAAATGCGCAGATATCAGGAGGAACACCGATGGCGAAGGCAGGTTACTGGGCAGTTACTGACGCTGAGGAGCGAAAGCAT
    ## 2 TACGTAGGTGACAAGCGTTGTCCGGATTTATTGGGCGTAAAGGGAGCGCAGGCGGTCTGTTTAGTCTAATGTGAAAGCCCACGGCTTAACCGTGGAACGGCATTGGAAACTGACAGACTTGAATGTAGAAGAGGAAAATGGAATTCCAAGTGTAGCGGTGGAATGCGTAGATATTTGGAGGAACACCAGTGGCGAAGGCGATTTTCTGGTCTAACATTGACGCTGAGGCTCGAAAGCGTG
    ## 3 TACGTAGGTGGCAAGCGTTATCCGGAATTATTGGGCGTAAAGCGCGCGTAGGCGGTTTTTTAAGTCTGATGTGAAAGCCCACGGCTCAACCGTGGAGGGTCATTGGAAACTGGAAAACTTGAGTGCAGAAGAGGAAAGTGGAATTCCATGTGTAGCGGTGAAATGCGCAGAGATATGGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGTAACTGACGCTGATGTGCGAAAGCGTG
    ## 4 TACGTAGGGTGCAAGCGTTGTCCGGAATTACTGGGCGTAAAGAGCTCGTAGGTGGTTTGTCACGTCGTCTGTGAAATTCCACAGCTTAACTGTGGGCGTGCAGGCGATACGGGCTGACTTGAGTACTGTAGGGGTAACTGGAATTCCTGGTGTAGCGGTGAAATGCGCAGATATCAGGAGGAACACCGATGGCGAAGGCAGGTTACTGGGCAGTTACTGACGCTGAGGAGCGAAAGCATG
    ## 5 TACGTAGGGTGCGAGCGTTGTCCGGAATTACTGGGCGTAAAGAGCTCGTAGGCGGTTTGTCACGTCGTCTGTGAAATCCTAGGGCTTAACCCTGGACGTGCAGGCGATACGGGCTGACTTGAGTACTACAGGGGAGACTGGAATTTCTGGTGTAGCGGTGGAATGCACAGATATCAGGAAGAACACCGATGGCGAAGGCAGGTCTCTGGGTAGTAACTGACGCTGAGGAGCGAAAGCATG
    ## 6 TACGTAGGTGGCAAGCGTTATCCGGAATTATTGGGCGTAAAGCGCGCGTAGGTGGTTTTTTAAGTCTGATGTGAAAGCCCACGGCTCAACCGTGGAGGGTCATTGGAAACTGGAAAACTTGAGTGCAGAAGAGGAAAGTGGAATTCCATGTGTAGCGGTGAAATGCGCAGAGATATGGAGGAACACCAGTGGCGAAGGCGACTTTCTGGTCTGTAACTGACGCTGATGTGCGAAAGCGTG
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1     15992       1       1    121         0      0      1   TRUE
    ## 2     13108       2       2    121         0      0      1   TRUE
    ## 3      6575       3       3    121         0      0      2   TRUE
    ## 4      2855       4       4    121         0      0      1   TRUE
    ## 5      2748       5       5    121         0      0      1   TRUE
    ## 6       460       6       3    121         0      0      2   TRUE

*“mergePairs()”* permet d’assembler chaque lecture forward avec sa
lecture reverse pour reconstituer la séquence complète de la région V4.
Il utilise pour cela *“dadaFs”* et *“dadaRs”* qui sont les ASVs trouvées
dans les lectures forward et reverse. Il utilise, également, *“filtFs”*
et *“filtRs”* qui sont les fichiers filtrés, pour savoir quel lecture
forward va avec quel lecture reverse.

## Interprétation

Les lectures forward et reverse sont fusionnés pour reconstituer la
séquence complète de la région V4. Pour le premier échantillon, le
chevauchement entre les deux lectures est de 121 pb, sans aucune
différence (nmismatch = 0, nindel = 0), ce qui confirme que les
paramètres de troncature laissent un chevauchement suffisant. La
séquence la plus abondante représente environ 37 % des lectures de
l’échantillon, ce qui est cohérent avec la dominance de quelques genres
décrite par De Boeck et al. (2017) dans le nasopharynx.

Environ 99 % des paires de lecture ont pu être fusionnées dans chaque
échantillon. C’est bien plus que dans l’article, où environ 26 % des
lectures filtrés ont été perdus à cette étape (Tableau supplémentaire
S1). Cette différence s’explique probablement par la troncature des
lectures reverse à 160 pb. En retirant leur fin de mauvaise qualité, la
zone de chevauchement ne contient que des bases fiables, ce qui limite
les désaccords entre les deux lectures. Les auteurs rejetaient toute
paire présentant au moins une base en désaccord.

------------------------------------------------------------------------

# **Construire une table de séquence**

``` r
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
```

    ## [1]  202 5190

*“makeSequenceTable()”* permet de rassembler les séquences fusionnées de
tous les échantillons dans un seul tableau, qu’on appelle table d’ASVs.

- Chaque ligne est un échantillon.
- Chaque colonne est une ASV
- Chaque case contient le nombre de lectures de cette ASV dans cet
  échantillon.

## Interprétation

Les séquences fusionnées de tous les échantillons sont rassemblées dans
une table d’ASVs, avec en lignes les 202 échantillons et en colonnes les
5 190 ASVs. Chaque case indique le nombre de lectures d’une ASV dans un
échantillon. Ce nombre total d’ASVs est élevé par rapport au tutoriel
(il y a 20 échantillons et 293 ASVs), car il cumule les ASVs de 202
échantillons venant de 100 personnes, dont beaucoup sont rares ou
propres à un seul échantillon. Il comprend aussi des chimères, qui
seront retirées après.

``` r
table(nchar(getSequences(seqtab)))
```

    ## 
    ##  240  241  244  254  270  275  281  285  287  288  294  296  302  310  317  341 
    ## 5172    1    2    1    2    1    2    1    1    1    1    1    1    1    1    1

On peut voir que 5 172 des 5 190 ASV (soit environ 99,7 %) mesurent
exactement 240 pb, et 18 ASV dépassent cette taille (dont 15 ASV de plus
de 251 pb).

La plus part des ASV font 240 pb car ce sont les paramètres de filtrage
qui nous permettent de savoir. Avec *“truncLen = c(240, 156)”* et
*“trimLeft = c(0, 35)”*, la lecture forward (240 pb) couvre le début de
la région V4, tandis que la lecture reverse est coupé de ses 35
premières bases puis coupé à 156 pb. Or cela reste dans la zone déjà
couverte par le forward (sans dépasser son extrémité). La séquence
fusionnée est donc plafonnée à 240 pb.

Donc, pour conclure, 99,7 % des ASVs (5 172 sur 5 190) mesurent
exactement 240 pb. Cette longueur correspond à celle de la lecture
forward après troncature : la lecture reverse, coupé de ses 35 premières
bases, ne couvre pas la fin de la région V4 (environ 253 pb). Les 18
ASVs plus longues proviennent probablement d’amplifications non
spécifiques, par exemple d’ADN humain ou encore d’indel ou d’artefact
résiduel de fusion/débruitage.

Les auteurs de l’article ont écarté les ASV de plus de 251 bases lors du
contrôle qualité. Le tableau S1 montre que cette étape n’a eu qu’un
impact limité sur le volume total des lectures, passant de 4 328 922 à 4
325 664 lectures (soit 3 258 lectures, moins de 0,1 %). Comme De Boeck
et al., qui ont retiré les ASVs de plus de 251 bases, nous les retirons
et ne gardons que les séquences de 240 pb.

### Retirer les 18 séquences de plus de 240 pb

``` r
seqtab2 <- seqtab[, nchar(colnames(seqtab)) == 240]
dim(seqtab2)
```

    ## [1]  202 5172

``` r
# Proportion de reads perdus en retirant ces séquences
1 - sum(seqtab2) / sum(seqtab)
```

    ## [1] 8.441708e-05

*“nchar(colnames(seqtab))”* permet de donner la longueur de chaque ASV.
*“== 240”* permet de garder seulement les colonnes de 240 pb. La
dernière ligne calcule la proportion de reads perdus.

Après le retrait des 18 ASVs de longueur différente de 240 pb, il reste
5 172 ASVs. Ces séquences ne représentaient que 0,008 % des lectures, ce
qui confirme qu’il s’agissait d’artefacts rares. De Boeck et
al. obtiennent une perte également négligeable à cette étape, d’environ
0,08 % des lectures.

``` r
table(nchar(getSequences(seqtab2)))
```

    ## 
    ##  240 
    ## 5172

La comparaison de la distribution des longueurs avant (seqtab) et après
(seqtab2) le filtrage confirme que seules les 18 ASVs de longueur
anormale ont été retirées. Les 5 172 ASVs de 240 pb sont toutes
conservées.

------------------------------------------------------------------------

# Supprimer les chimères

``` r
seqtab.nochim1 <- removeBimeraDenovo(seqtab2, method="consensus", multithread=TRUE, verbose=TRUE)
```

    ## Identified 588 bimeras out of 5172 input sequences.

``` r
dim(seqtab.nochim1)
```

    ## [1]  202 4584

Définition d’une chimère : Pendant la PCR, il arrive qu’une copie de
l’ADN s’arrête en cours de route. Ce morceau incomplet peut ensuite se
fixer sur la séquence d’une autre bactérie et être complété à partir
d’elle. On obtient une séquence artificielle, moitié bactérie A, moitié
bactérie B, qui n’existe pas dans la nature. DADA2 ne peut pas la
repérer comme une erreur de séquençage, car elle est lue correctement.

Pour chaque ASV, *“removeBimeraDenovo()”* permet de chercher si elle
peut être reconstituée exactement en assemblant le début d’une ASV plus
abondante et la fin d’une autre ASV plus abondante. Si c’est le cas,
c’est une chimère formée de deux parents.

Le mot *“de novo”* veut dire qu’on n’utilise pas de base de données de
référence. Les parents sont cherchés parmi les ASVs des propres données
de l’article.

*“method =”consensus”“* permet de faire une recherche échantillon par
échantillon. Une ASV est retirée si elle est identifiée comme chimère
dans la majorité des échantillons où elle apparaît.

## Interprétation

Il y a 588 chimères sur 5 172 ASVs, soit environ 11 % des ASVs. Dans le
tutoriel, environ 20 % des ASVs étaient des chimères (61 sur 293). La
proportion de chimère de l’article est plus faible, mais du même ordre.

Ce chiffre compte les ASVs, pas les lectures. Les chimères sont
généralement rares. Elles représentent beaucoup de séquences
différentes, mais peu de lecture. Dans le tutoriel, environ 20 % des
ASVs étaient des chimères, mais elles ne représentaient qu’environ 4 %
des lectures.

Les auteurs ont perdu très peu de lectures à cette étape, de 4 360 521 à
4 328 922 d’après le tableau S1, soit environ 0,7 % des reads.

Pour conclure, les chimères sont des séquences artificielles formées
pendant la PCR par l’assemblage de deux séquences parentes. La fonction
*“removeBimeraDenovo()”* en identifie 588 sur 5 172 ASVs (environ 11 %),
qui sont retirées. Il reste 4584 ASVs. La méthode consensus identifie
les chimères échantillon par échantillon, puis retire celles qui sont
détectées comme chimères dans la majorité des échantillons où elles
apparaissent.

``` r
sum(seqtab.nochim1)/sum(seqtab2)
```

    ## [1] 0.9936123

Cette ligne de code permet de donner la proportion de lecture conservés
après le retrait des chimères.

On voit 0,9936, c’est-à-dire que 99,36% des lectures sont conservés
après le retrait des chimères. On perd seulement 0,64 % des lectures.

Les chimères représentent environ 11% des ASVs, mais seulement 0,64% des
lectures (99,36 % des lectures sont conservés). Ce sont donc des
séquences nombreuses mais rares, ce qui est attendu pour des artefacts
de PCR. Ce résultat est très proche de celui de De Boeck et al., qui
perdent environ 0,7 % des lectures à cette étape.

------------------------------------------------------------------------

# Suivi des lectures

``` r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim1))

colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
```

    ##            input filtered denoisedF denoisedR merged nonchim
    ## ERR2174430 60203    42619     42559     42520  42292   42215
    ## ERR2174431 38473    25377     25293     25334  25155   25155
    ## ERR2174432 58365    39784     39697     39580  39255   39113
    ## ERR2174433 55129    37321     37213     37190  36708   36708
    ## ERR2174434 64880    44648     44473     44519  44002   44002
    ## ERR2174435 21583    13713     13664     13656  13603   13603

Ce tableau fait le bilan de tout le pipeline. Pour ces 6 échantillons,
on garde au final 63 à 70 % des lectures de départ, et presque toutes
les pertes viennent du filtrage.

D’abord on crée une fonction *“getN”* qui permet de compter le nombre
total de lectures dans un objet DADA2. *“getUniques()”* permet de donner
le nombre de lectures de chaque séquence, et *“sum()”* les additionne.

*“sapply(dadaFs, getN)”* permet d’appliquer *“getN”* à chaque
échantillon de “*dadaFs”*, ce qui donne le nombre de lectures après
débruitage. On fait de même pour *“dadaRs”* et *“mergers”*.
*“rowSums(seqtab.nochim)”* permet d’additionner chaque ligne de la table
finale, ce qui donne le nombre de lectures par échantillon après le
retrait des chimères. *“cbind()”* permet de coller toutes ces colonnes
côte à côte, avec *“out”* (avant et après filtrage) en premier.

## Interprétation

Par exemple, pour l’échantillon 1, il y a au début 60203 lecture, puis à
la fin il reste 42215 lecture. On a concerver 70% des lectures après
toutes ces étapes.

Les pertes ont lieu presque uniquement au filtrage. De *“input”* à
*“filtered”*, on perd environ 30 % des lectures. Ensuite, chaque étape
fait perdre moins de 1 % : le débruitage (denoised), la fusion (merged)
et les chimères (nonchim). C’est exactement ce que recommande le
tutoriel. Il ne devrait pas y avoir de grosse perte en dehors du
filtrage. Si c’était le cas, ce serait le signe d’un problème, par
exemple des lectures trop courts pour se chevaucher.

Si on compare les analyses faites là avec l’analyse de l’article, on a
deux analyses très proche au niveau de filtrage pour l’article on a 64%
des lectures aprè le fitrage et pour mes analyses on a entre 63 à 71%
après le filtrage de qualité. Puis à la fusion, les auteurs de l’article
perdent environ 26% (47% des lectures) des lectures filtrés, alors que
nos analyse montre moins de 1% (63 à 70%). C’est probablement lié à la
troncature des reverse, qui élimine leur fin de mauvaise qualité avant
la fusion. A la fin, on gardes environ 2/3 des lecturs bruts, contre un
peu moins de la moitié dans l’article.

Donc, pour conclure, le tableau de suivi montre le nombre de lectures de
chaque échantillon à chaque étape du pipeline. L’essentiel de la perte a
lieu au filtrage (environ 30 % des reads). Les étapes suivantes
(débruitage, fusion, retrait des chimères) font chacune perdre moins de
1 % des lectures, ce qui indique que le pipeline s’est déroulé sans
problème. Au final, environ deux tiers des lectures bruts sont
conservés, contre environ 47 % chez De Boeck et al. Cette différence
vient surtout de l’étape de fusion, où les auteurs perdent environ un
quart de leurs lectures filtrés.

``` r
colSums(track)            # total de reads à chaque étape
```

    ##     input  filtered denoisedF denoisedR    merged   nonchim 
    ##   7376017   4768853   4752186   4748562   4690994   4660636

``` r
round(colSums(track) / sum(track[, "input"]) * 100, 1)  # en % des reads bruts
```

    ##     input  filtered denoisedF denoisedR    merged   nonchim 
    ##     100.0      64.7      64.4      64.4      63.6      63.2

Sur l’ensemble des 202 échantillons, 63,2% des lectures bruts sont
conservés à la fin du pipeline (4 660 636 sur 7 376 017). Le filtrage
conserve 64,7% des lectures, une proportion presque identique à celle de
De Boeck et al., qui en gardent 63,9%. Le retrait des chimères donne
aussi des résultats très proches (moins de 1% de lectures perdus). La
principale différence concerne la fusion des paires. Nous conservons 98
% des lectures filtrés (63,6%), contre 74% (47,3%) pour les auteurs.
Cette différence s’explique probablement par la troncature des lectures
reverse, qui retire leur fin de mauvaise qualité et limite les
désaccords dans la zone de chevauchement. En contrepartie, nos ASVs
mesurent 240 pb et ne couvrent pas l’extrémité de la région V4. Au
final, nous conservons 63% des lectures bruts, contre 47% dans
l’article.

------------------------------------------------------------------------

# Attribuer une taxonomie

``` r
taxa1 <- assignTaxonomy(seqtab.nochim1, "/home/rstudio/Article-/silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread=FALSE)
```

Cette fonction donne un nom de bactérie à chacune des 4 584 ASVs, du
règne jusqu’au genre : Kingdom, Phylum, Class, Order, Family, Genus.
Elle compare chaque ASV à la base de données SILVA, qui contient des
milliers de séquences d’ARNr 16S de bactéries déjà identifiées.

``` r
# Extraire les séquences et diviser en lots
seqs <- rownames(taxa1)
chunk_size <- 300
chunks <- split(seqs, ceiling(seq_along(seqs) / chunk_size))

# Assigner l'espèce par lot
taxa_list <- lapply(chunks, function(sub_seqs) {
  sub_taxa <- taxa1[sub_seqs, ]
  addSpecies(
    sub_taxa,
    "/home/rstudio/Article-/silva_v138.2_assignSpecies.fa.gz",
    tryRC = TRUE
  )
})

# Rassembler les résultats
taxa1_final <- do.call(rbind, taxa_list)
```

Cette fonction ajoute une colonne Species (l’espèce). Elle fonctionne
différemment : elle cherche une correspondance exacte, à 100 %, entre
l’ASV et une séquence de référence. Une espèce n’est donnée que si l’ASV
correspond exactement à cette espèce et que le genre trouvé avant est le
même. C’est très strict, car une seule base de différence peut séparer
deux espèces.

D’abord, on extrait les noms des séquences et on définit une taille de
lot à 300. La fonction *“split”* découpe ensuite la grande liste en
petits paquets. Ensuite, *“lapply”* applique addSpecies sur chaque
paquet individuellement, ce qui consomme beaucoup moins de RAM. Enfin,
*“do.call”* rassemble toutes ces petites tables en une seule grande
table finale.

Pour éviter un manque de mémoire, l’assignation des espèces est faite
par lots de 300 ASVs. Chaque lot est traité séparément par
*“addSpecies()”*, puis les résultats sont rassemblés dans une seule
table.

On s’attend a voir beaucoup d’ASVs avec NA pour l’espèce. Et cela est
normal, parce que la région V4 est courte et que nos séquences ne font
que 240 pb. Les espèces d’un même genre ont souvent une région V4
identique. C’est le cas de nombreuses espèces de Streptococcus,
Staphylococcus ou Corynebacterium, justement très présentes dans le nez.
Les auteurs de l’article travaillent d’ailleurs surtout au niveau du
genre et des ASVs, pas de l’espèce.

Les auteurs ont utilisé SILVA 123 (2015), et ici on utilise SILVA 138.2,
plus récente. La classification des bactéries a changé entre les deux
versions, et certains genres ont été renommés ou regroupés. On pourrait
donc trouver quelques noms un peu différents de ceux de l’article.

``` r
taxa1.print <- taxa1_final   # copie pour l'affichage
rownames(taxa1.print) <- NULL   # retire les séquences (trop longues à afficher)
head(taxa1.print)
```

    ##      Kingdom    Phylum           Class                 Order             
    ## [1,] "Bacteria" "Actinomycetota" "Actinobacteria"      "Mycobacteriales" 
    ## [2,] "Bacteria" "Bacillota"      "Bacilli"             "Lactobacillales" 
    ## [3,] "Bacteria" "Pseudomonadota" "Gammaproteobacteria" "Pseudomonadales" 
    ## [4,] "Bacteria" "Bacillota"      "Bacilli"             "Staphylococcales"
    ## [5,] "Bacteria" "Actinomycetota" "Actinobacteria"      "Mycobacteriales" 
    ## [6,] "Bacteria" "Actinomycetota" "Actinobacteria"      "Mycobacteriales" 
    ##      Family               Genus             Species         
    ## [1,] "Corynebacteriaceae" "Corynebacterium" NA              
    ## [2,] "Carnobacteriaceae"  "Dolosigranulum"  "pigrum"        
    ## [3,] "Moraxellaceae"      "Moraxella"       NA              
    ## [4,] "Staphylococcaceae"  "Staphylococcus"  NA              
    ## [5,] "Corynebacteriaceae" "Corynebacterium" NA              
    ## [6,] "Corynebacteriaceae" "Lawsonella"      "clevelandensis"

Les six ASVs les plus abondantes appartiennent aux genres
*Corynebacterium* (deux ASVs), *Dolosigranulum*, *Moraxella*,
*Staphylococcus* et *Lawsonella*. Ces résultats sont cohérents avec De
Boeck et al. (2017), qui décrivent un profil mixte à *Staphylococcus*,
*Corynebacterium* et *Dolosigranulum*, majoritaire dans le nez, ainsi
que des profils dominés par *Moraxella*. Les noms de phylums diffèrent
de ceux de l’article (*Bacillota* au lieu de *Firmicutes*, par exemple),
car SILVA 138.2 utilise la nomenclature mise à jour en 2021.

Les espèces trouvées sont, *Dolosigranulum pigrum* qui est une espèce
donnée par les auteurs. C’est une bactérie typique du nez, souvent
associée à un microbiote en bonne santé. Il y a aussi *Lawsonella
clevelandensis* C’est aussi la seule espèce décrite de ce genre. Elle
n’apparaît pas dans l’article, sûrement parce que le genre Lawsonella
n’existait pas encore dans SILVA 123.

L’assignation au niveau de l’espèce identifie *Dolosigranulum pigrum*,
comme De Boeck et al., ainsi que *Lawsonella clevelandensis*, un genre
absent de la version de SILVA utilisée par les auteurs. Les autres ASVs
abondantes (*Corynebacterium*, *Moraxella*, *Staphylococcus*) n’ont pas
d’espèce assignée (NA), car plusieurs espèces partagent la même séquence
V4. Les auteurs rencontrent la même limite. Ils proposent plusieurs
espèces possibles pour *Corynebacterium* et *Moraxella*, et ne peuvent
pas distinguer les espèces de *Staphylococcus*.

------------------------------------------------------------------------

# Évaluer la précision

``` r
unqs.mock <- seqtab.nochim1["Mock"]
unqs.mock <- sort(unqs.mock[unqs.mock>0], decreasing=TRUE)
cat("DADA2 inferred", length(unqs.mock), "sample sequences present in the Mock community.\n")
```

    ## DADA2 inferred 0 sample sequences present in the Mock community.

``` r
mock.ref <- getSequences(file.path(path, "HMP_MOCK.v35.fasta"))
match.ref <- sum(vapply(names(unqs.mock), function(x) any(grepl(x, mock.ref)), FUN.VALUE = logical(1)))
cat("Of those,", sum(match.ref), "were exact matches to the expected reference sequences.\n")
```

    ## Of those, 0 were exact matches to the expected reference sequences.

Le jeu de données de De Boeck et al. ne contient pas de communauté Mock
(communauté artificielle de composition connue). Le code du tutoriel
renvoie donc 0 séquence, non pas parce que DADA2 a échoué, mais parce
qu’il n’y a aucun échantillon Mock à analyser. La précision du pipeline
n’a donc pas pu être évaluée de cette manière. Elle a été vérifiée
autrement : par le suivi du nombre de lectures à chaque étape, par la
comparaison avec le Tableau S1 de l’article, et par la cohérence des
genres identifiés avec ceux décrits par les auteurs.

Les contrôles négatifs seront utilisés pour identifier et retirer les
contaminants.

------------------------------------------------------------------------

# Phyloseq

## Principe phyloseq

Le package phyloseq est un outil conçu pour l’analyse, la manipulation
et la visualisation de données de microbiome. Une fois les données
structurées dans un objet phyloseq on peut les visualiser en générant
des graphiques de diversité (alpha-diversité, bêta-diversité). On peut
filter et agréger les données en regroupant les abondances par niveau
taxonomique et on peut exporter les données en transférant les données
vers d’autres packages statistiques.

### Instalation igraph, phyloseq, Biostring et ggplot2

``` r
install.packages("igraph", type = "source")
```

    ## Installing package into '/usr/local/lib/R/site-library'
    ## (as 'lib' is unspecified)

``` r
BiocManager::install("phyloseq", update = FALSE)
```

    ## 'getOption("repos")' replaces Bioconductor standard repositories, see
    ## 'help("repositories", package = "BiocManager")' for details.
    ## Replacement repositories:
    ##     CRAN: https://p3m.dev/cran/__linux__/noble/latest

    ## Bioconductor version 3.23 (BiocManager 1.30.27), R 4.6.1 (2026-06-24)

    ## Warning: package(s) not installed when version(s) same as or greater than current; use
    ##   `force = TRUE` to re-install: 'phyloseq'

``` r
library(phyloseq); packageVersion("phyloseq")
```

    ## [1] '1.56.0'

Le package phyloseq (version 1.56.0), installé depuis Bioconductor,
permet de regrouper la table d’ASVs, la taxonomie et les métadonnées
dans un seul objet, puis de réaliser les analyses de diversité et les
graphiques. Le package igraph, nécessaire à phyloseq, a été compilé
depuis les sources pour éviter des problèmes d’installation sur le
serveur.

``` r
library(Biostrings); packageVersion("Biostrings")
```

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## 
    ## Attaching package: 'IRanges'

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     distance

    ## Loading required package: XVector

    ## Loading required package: Seqinfo

    ## 
    ## Attaching package: 'Biostrings'

    ## The following object is masked from 'package:base':
    ## 
    ##     strsplit

    ## [1] '2.80.2'

``` r
library(ggplot2); packageVersion("ggplot2")
```

    ## [1] '4.0.3'

``` r
theme_set(theme_bw())
```

On définit un thème graphique à fond blanc pour tous les graphiques
suivants, plus lisible pour le rapport.

------------------------------------------------------------------------

``` r
samples.out <- rownames(seqtab.nochim1)
metadata <- read.csv("/home/rstudio/Article-/SraRunTable.csv")
rownames(metadata) <- metadata$Run

samdf <- data.frame(Sample_name = metadata[samples.out, "Sample_name"])
rownames(samdf) <- samples.out

samdf$Type <- NA
samdf$Type[grepl("-N-", samdf$Sample_name)]  <- "nez"
samdf$Type[grepl("-NF-", samdf$Sample_name)] <- "nasopharynx"
samdf$Type[grepl("^NC-", samdf$Sample_name)] <- "controle_negatif"
samdf$Type[grepl("^PCR-", samdf$Sample_name)] <- "controle_PCR"
samdf$Participant <- ifelse(grepl("^CON-", samdf$Sample_name),
                            sub("^CON-(\\d+)-.*", "\\1", samdf$Sample_name), NA)
table(samdf$Type)
```

    ## 
    ## controle_negatif     controle_PCR      nasopharynx              nez 
    ##               12                8               96               86

Les deux premières lignes et le *“rownames(samdf) \<- samples.out”* sont
les mêmes que dans le tutoriel. Seule la façon de remplir les colonnes
change, parce que l’information vient du SraRunTable et pas du nom de
fichier.

Dans le tutoriel, les métadonnées (sexe, numéro de la souris, jour de
prélèvement) sont extraites des noms d’échantillons. Les échantillons de
l’article étant nommés par leur identifiant ENA (ERR…), les métadonnées
sont récupérées dans le fichier SraRunTable. Le type d’échantillon (nez,
nasopharynx, contrôle négatif ou contrôle PCR) et le numéro du
participant sont déduits de la colonne Sample_name. C’est pour cela
qu’il a fallu changer le code en fonction des metadonnées de l’article.

``` r
ps <- phyloseq(otu_table(seqtab.nochim1, taxa_are_rows=FALSE),
               sample_data(samdf),
               tax_table(taxa1_final))

# Aucun échantillon Mock dans nos données : cette ligne ne retire rien
ps <- prune_samples(sample_names(ps) != "Mock", ps) 
```

Contrairement au tutoriel, aucun échantillon Mock n’est retiré, puisque
notre jeu de données n’en contient pas. Les contrôles négatifs sont
conservés à ce stade pour identifier les contaminants.

------------------------------------------------------------------------

``` r
dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 4584 taxa and 202 samples ]
    ## sample_data() Sample Data:       [ 202 samples by 3 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 4584 taxa by 7 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 4584 reference sequences ]

Pour l’instant, chaque ASV porte comme nom sa séquence de 240 lettres,
ce qui est illisible dans les tableaux et les graphiques.
*DNAStringSet(taxa_names(ps))* transforme ces séquences en objet ADN
(avec Biostrings), et *merge_phyloseq()* les range dans *ps*, dans une
partie appelée *refseq*. On ne les perd donc pas. *taxa_names(ps) \<-
paste0(“ASV”, …)* renomme les ASVs ASV1, ASV2, ASV3…, de la plus
abondante à la moins abondante. *ps* affiche le résumé de l’objet.

L’objet phyloseq rassemble la table d’abondances (4 584 ASVs dans 202
échantillons), les métadonnées (type d’échantillon et participant), la
taxonomie (7 niveaux, du règne à l’espèce) et les séquences des ASVs.
Les ASVs sont renommées ASV1 à ASV4584 par ordre d’abondance
décroissante, pour faciliter la lecture.

------------------------------------------------------------------------

------------------------------------------------------------------------

# **Analyse des données de l’article**

# Nettoyage

Le tutoriel passe directement aux graphiques. Mais les données ici
contiennent des contrôles et peut-être des séquences non bactériennes,
que les auteurs ont retirés avant leurs analyses. Ils ont éliminé les
ASVs classées comme Archaea, chloroplastes ou mitochondries, et gardé
seulement les échantillons avec plus de 1000 reads au total.

``` r
# 1. Garder seulement les bactéries (retirer Archaea, chloroplastes, mitochondries)
ps.bact <- subset_taxa(ps, Kingdom == "Bacteria" &
                         (is.na(Order)  | Order  != "Chloroplast") &
                         (is.na(Family) | Family != "Mitochondria"))

# 2. Garder seulement les échantillons du nez et du nasopharynx (retirer les contrôles)
ps.ech <- subset_samples(ps.bact, Type %in% c("nez", "nasopharynx"))

# 3. Garder seulement les échantillons avec plus de 1000 reads
ps.ech <- prune_samples(sample_sums(ps.ech) > 1000, ps.ech)

# 4. Retirer les ASVs qui ne sont plus présentes dans aucun échantillon
ps.ech <- prune_taxa(taxa_sums(ps.ech) > 0, ps.ech)

ps.ech
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 4195 taxa and 178 samples ]
    ## sample_data() Sample Data:       [ 178 samples by 3 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 4195 taxa by 7 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 4195 reference sequences ]

``` r
table(sample_data(ps.ech)$Type)
```

    ## 
    ## nasopharynx         nez 
    ##          93          85

*subset_taxa()* permet de garder les ASVs dont le règne est Bacteria, et
qui ne sont ni des chloroplastes (ADN de plantes) ni des mitochondries
(ADN humain). *is.na(…)* permet d’éviter de retirer les ASVs dont
l’ordre ou la famille est inconnu. *subset_samples()* permet de garder
uniquement les échantillons dont le Type est nez ou nasopharynx.
*sample_sums()* donne le nombre total de lecture de chaque échantillon,
et *prune_samples()* retire ceux qui en ont 1 000 ou moins, comme dans
l’article. *taxa_sums()* donne le nombre total de lectures de chaque
ASV. Les ASVs qui n’étaient présentes que dans les contrôles tombent à 0
et sont retirées.

Comme De Boeck et al., on retire les ASVs non bactériennes (Archaea,
chloroplastes, mitochondries), les contrôles, puis les échantillons
ayant moins de 1 000 lectures. Il reste 178 échantillons (93 du
nasopharynx et 85 du nez) et 4192 ASVs. Ces effectifs sont très proches
de ceux de l’article (92 et 84 échantillons). La légère différence
s’explique probablement par un critère supplémentaire des auteurs, qui
exigeaient au moins cinq fois plus de reads que dans les contrôles
négatifs.

------------------------------------------------------------------------

# *Visualiser l’alpha-diversité :*

``` r
plot_richness(ps.ech, x = "Type", measures = c("Observed", "Shannon", "Simpson"),
              color = "Type")
```

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the phyloseq package.
    ##   Please report the issue at <https://github.com/joey711/phyloseq/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](Article_DADA2_files/figure-gfm/unnamed-chunk-42-1.png)<!-- -->

``` r
p <- plot_richness(ps.ech, x = "Type", measures = c("Observed", "Shannon", "Simpson"),
                   color = "Type")
p + geom_boxplot(alpha = 0.3, outlier.shape = NA)
```

![](Article_DADA2_files/figure-gfm/unnamed-chunk-43-1.png)<!-- -->

``` r
rich <- estimate_richness(ps.ech, measures = c("Observed", "Shannon", "Simpson"))
rich$Type <- sample_data(ps.ech)$Type
aggregate(cbind(Observed, Shannon, Simpson) ~ Type, data = rich, FUN = median)
```

    ##          Type Observed  Shannon   Simpson
    ## 1 nasopharynx       60 2.072253 0.7527015
    ## 2         nez       88 2.131379 0.7630196

``` r
wilcox.test(Observed ~ Type, data = rich)
```

    ## 
    ##  Wilcoxon rank sum test with continuity correction
    ## 
    ## data:  Observed by Type
    ## W = 2487, p-value = 1.984e-05
    ## alternative hypothesis: true location shift is not equal to 0

``` r
wilcox.test(Shannon ~ Type, data = rich)
```

    ## 
    ##  Wilcoxon rank sum test with continuity correction
    ## 
    ## data:  Shannon by Type
    ## W = 3803, p-value = 0.6644
    ## alternative hypothesis: true location shift is not equal to 0
