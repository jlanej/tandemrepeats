# What the field offers

This belongs to [README.md](README.md). Read on 30 December 2026 in PubMed, PMC, bioRxiv, arXiv and the tools' own repositories. None of it was run here.

| family | what it does | what it would add here | verdict |
| --- | --- | --- | --- |
| Spectra of periods from the distances between equal words: NTRprism [1,2], GRM [3], TRASH [4]; identity squares: AniAnn's [5] | For each short word, how far back it last stood; the commonest distance is the period. | Periods beyond 2,000 and periods inside periods, for arrays already found. | **Adopt the idea**, read by steps: `periods.py`. On the made-up plain sets the highest value of such a spectrum names the set in 516 of 521 (here and below, a length within 3% of the planted one counts as naming it). |
| Cutting an array into known monomers and reading the string: StringDecomposer [6], HORmon [7], HiCAT [8]; without a template: TRASH [4], SRF [9], CENdetectHOR [10] | Monomers are classified against a template, and the higher-order repeat is a cycle or a compression of the string. | The order of the kinds of unit inside a set, not only its length. | **Leave.** They need a monomer template or hours for one array, and none reproduces the annotation of alpha satellite: TRASH matched its period on 17 of 24 chromosomes [4], CENdetectHOR on 13 of 23 [10]. |
| Sets of motifs shared across genomes: vamos [11], uTR [12], TRviz [13], TRGT [14], MotifScope [15] | One alphabet of units for a locus across genomes, and each allele as a string in it. | Nothing for one genome. For several, see the last part. | **Later**, with the other genomes. |
| Hidden-state models: tantan [16], ULTRA [17] | Each base is compared with the base one period back, with states for bases gained and lost. | Looser arrays, at a stated rate of false finds. No units over a few hundred bases, no hierarchy. | **Leave.** ULTRA took 115 CPU hours on this genome with periods up to 500 [17]. |
| Exact combinatorics: maximal repetitions [18], mreps [19] | Every run of exact copies, in linear time; a fixed number of changed bases, none gained or lost. | Nothing: exact runs hold 7.0% of the bases in arrays. | **Leave.** |
| Search with a consensus or a profile: RepeatMasker and Dfam [20,21] | Each copy is laid against a model of its family, not against its neighbour. | Copies far from one another and near a consensus: 1.15 Mb of beta satellite here. | **Later.** |
| Fourier spectra: Spectral Repeat Finder [22], RepeatOBserver [23] | Power at each period, in windows. | Nothing the shares of `periods.py` do not give; no bounds and no unit. | **Leave.** |
| Newer finders: longdust [24], a review of 39 tools [25] | Intervals of low complexity; a survey. | No units. longdust's authors say there is no truth to score finders against, and the review reports none. | **Leave.** |

## Two earlier conclusions, checked

- **"A spectrum of periods must score the whole series of multiples, or an array of dimers reports the dimer."** It holds, for another reason than the one given. NTRprism's script keeps, for each 6-base word, the distance back to where it last stood, and reports the highest value of the mean spectrum and nothing else (read twice, independently). Read that way on made-up arrays whose kinds of unit come two by two, it names the pair in 186 of 540, and in 19 of the 240 in which the set is the better length. The cause is not multiples, which fade in such a spectrum: a word that both units of a pair hold comes again one pair on, never one set on. The plain highest share does fail by multiples, naming one in 66 of 521 plain sets. Steps, or the ratio of neighbouring multiples that AniAnn's uses [5], is what a reading needs.
- **"The higher-order repeats of alpha satellite are better taken from the annotation than rebuilt."** It holds for their names on this genome: the annotation names every array, from profiles built by hand, and no tool reproduces it [4,7,10]. It does not carry to other genomes, which hold higher-order repeats that CHM13 lacks [26], nor to beta satellite and the satellites built from AATGG, which have no such annotation. Their lengths can be read from any genome by `periods.py`.

## For the work that sets other genomes beside this one

- **Do not match arrays by their ends or by unit length.** A contig of another assembly may lie on the other strand, and that alone changes 15.5% of chr21's arrays. Match by the bases shared and by the unit as a sequence, with its starting base and strand set aside.
- **Compare large satellites by the lengths at which they repeat**, not by the one unit reported: which level is reported varies from array to array, and it comes from the middle of the array.
- **A shared vocabulary.** For three or four genomes the lossless choice is the one `tandem.py --shared` already makes: one alphabet for all arrays with the same unit, every exact unit a letter. vamos [11] goes further and merges rare units into common ones within a stated cost, which suits hundreds of genomes and loses the rare variants; if that is wanted, keep the exact spelling beside it. Strings of units are then compared by alignment, with scores for how alike two units are [13,15].
- **Units over 2,000** need the second table in every genome, or the arrays of one genome will be set beside nothing in another.

## What was read

Three helper sessions read these and reported what each had open; the author of the report read none of the papers. One point was read a second time, independently: the script of NTRprism [2]. "Full text" is the open text in PubMed Central. No dataset was fetched and no tool was installed or run.

1. Altemose N et al. 2022. Complete genomic and epigenetic maps of human centromeres. Science 376:eabl4178. doi:10.1126/science.abl4178. Main text; supplement not opened.
2. Altemose N. NTRprism v0.22, `NTRprism_ProcessFasta_v0.22.pl` and README, github.com/altemose/NTRprism. Code, read twice.
3. Gluncic M, Paar V. 2013. Nucleic Acids Res 41:e17. doi:10.1093/nar/gks721. Full text.
4. Wlodzimierz P, Hong M, Henderson IR. 2023. TRASH. Bioinformatics 39:btad308. doi:10.1093/bioinformatics/btad308. Full text and parts of the code.
5. Sweeten A, Schatz MC, Phillippy AM. 2026. AniAnn's. Bioinformatics 42:btag581. doi:10.1093/bioinformatics/btag581. The preprint in full (doi:10.64898/2026.01.27.702063).
6. Dvorkina T, Bzikadze AV, Pevzner PA. 2020. StringDecomposer. Bioinformatics. doi:10.1093/bioinformatics/btaa454. Full text.
7. Kunyavskaya O et al. 2022. HORmon. Genome Res 32:1137. doi:10.1101/gr.276362.121. Full text.
8. Gao S et al. 2023. HiCAT. Genome Biol 24:58. doi:10.1186/s13059-023-02900-5. Full text.
9. Zhang Y, Chu J, Cheng H, Li H. 2023. Satellite Repeat Finder. Genome Res 33:1994. doi:10.1101/gr.278005.123. Full text.
10. Daponte A et al. 2025. CENdetectHOR. bioRxiv. doi:10.1101/2025.01.07.631657. Preprint, most of it.
11. Ren J, Gu B, Chaisson MJP. 2023. vamos. Genome Biol 24:175. doi:10.1186/s13059-023-03010-y. Full text.
12. Masutani B, Kawahara R, Morishita S. 2023. uTR. Bioinformatics 39:btad185. doi:10.1093/bioinformatics/btad185. Full text.
13. Park J, Kaufman E, Valdmanis PN, Bafna V. 2023. TRviz. Bioinform Adv 3:vbad058. doi:10.1093/bioadv/vbad058. Full text.
14. Dolzhenko E et al. 2024. TRGT. Nat Biotechnol 42:1606. doi:10.1038/s41587-023-02057-3. Full text.
15. Zhang Y et al. 2025. MotifScope. Genome Res 35:850. doi:10.1101/gr.279278.124. Full text.
16. Frith MC. 2011. tantan. Nucleic Acids Res 39:e23. doi:10.1093/nar/gkq1212. Full text.
17. Olson DR, Wheeler TJ. 2024. ULTRA. Bioinform Adv 4:vbae149. doi:10.1093/bioadv/vbae149. Full text; supplement not read.
18. Kolpakov R, Kucherov G. 1999. Finding maximal repetitions in a word in linear time. FOCS 1999. First two pages.
19. Kolpakov R, Bana G, Kucherov G. 2003. mreps. Nucleic Acids Res 31:3672. doi:10.1093/nar/gkg617. Full text.
20. Wheeler TJ et al. 2013. Dfam. Nucleic Acids Res 41:D70. doi:10.1093/nar/gks1265. Full text.
21. Hubley R et al. 2016. The Dfam database of repetitive DNA families. Nucleic Acids Res. doi:10.1093/nar/gkv1272. Full text.
22. Sharma D et al. 2004. Spectral Repeat Finder. Bioinformatics 20:1405. doi:10.1093/bioinformatics/bth103. Abstract and the server's pages.
23. Elphinstone C et al. 2025. RepeatOBserver. Mol Ecol Resour 25:e14084. doi:10.1111/1755-0998.14084. Full text.
24. Li H, Li B. 2025. Finding low-complexity DNA sequences with longdust. arXiv:2509.07357. Full text.
25. Liu Q, Li J. 2026. Brief Bioinform 27:bbag031. doi:10.1093/bib/bbag031. Abstract and the parts on finding and on evaluation.
26. Gao S, Oshima KK et al. 2026. Nature. doi:10.1038/s41586-026-10841-9. Abstract and the paragraphs on annotation.

Also read and not cited: Tandem Repeats Finder (Benson 1999, doi:10.1093/nar/27.2.573), TideHunter, mTR, EquiRep, HiCAT-human, Alpha-CENTAURI, GRMhor, TRExplorer, Adotto, danbing-tk, WSD, and the pages of the UCSC tracks for this genome.
