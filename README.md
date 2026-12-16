# OpenBind Blind Challenge Submission

The [OpenBind Blind Challenge](https://huggingface.co/spaces/openadmet/openbind-blind-challenge-1), in partnership with OpenADMET and the ASAP Discovery Consortium, has provided a set of 400 compounds for which crystal structures of their complexes with the Zika virus (ZIKV) serine protease have been obtained and will be used to score the participants' submissions.

This GitHub repository contains the code that was used in order to reproduce the data and similar results to ours, as the seeds you will use in the GA runs will be different.

## Results

The prepared ligands, as well as the ligand docking poses and complexes will be released after the submission deadline.

## Methods

Our results were obtained by the following procedure: 

First, the **PDB 9RM6**<sup>[[1](https://www.rcsb.org/structure/9RM6)]</sup> structure was cleaned and prepared in **MOE 2022.02**<sup>[[2](https://www.chemcomp.com/en/Products.htm)]</sup>. The test ligands were embedded as conformers and minimized using the ETKDGv3 algorithm and the MMFF as implemented in the **RDKit 2026.3.4**<sup>[[3](https://www.rdkit.org/)]</sup>. They were then protonated and minimized again in **MOE 2022.02**<sup>[[2](https://www.chemcomp.com/en/Products.htm)]</sup> using the MMFF94x force field.

Due to a failure of the automatic protonation and washing step for some sulphonamide-containing compounds, this was performed manually, the compounds were minimized as described above, and were redocked as described in the following.

Docking experiments using **CCDC GOLD (CSD2020)**<sup>[[4](https://www.ccdc.cam.ac.uk/solutions/software/gold/)]</sup> were performed both on the holo protein structure without any bound waters, as well as using the crystallization waters found in the **PDB 9RM6**. The binding pocket was determined by the natively bound ligand in **PDB 9RM6**<sup>[[1](https://www.rcsb.org/structure/9RM6)]</sup> and a radius of 8 Å from that was applied in order to capture the amino acid atoms defining the binding site. For every ligand, a search thoroughness of 200% on 100 docking runs was applied. In the scenario that used the crystal waters, the waters were set up to be removable by the docking algorithm in the course of the optimization if needed and freedom to rotate and translate to a maximum of 2 Å from the original position was allowed. Poses were scored using ChemPLP and rescored using GoldScore. Only the top 20 poses by ChemPLP were saved. The docking poses of the test ligands were manually inspected by J. M. and S. G..

Because the unconstrained docking solutions of some of the compounds didn't seem to align with the chemical intuition of the scientists, all test compounds were also redocked using flipping of ring free corners enabled, ring conformations were matched to templates if such were available, and a hydrogen bond constraint to A:Asp83 was performed. The complexes for submission were selected by a final manual inspection and minimization in **MOE 2022.02**<sup>[[2](https://www.chemcomp.com/en/Products.htm)]</sup> if needed.

The ligand residue name and chain ID in the .pdb files was corrected automatically via a Rocky Linux 8.10 bash script. The submitted complexes were deprotonated and saved using the **RDKit 2026.3.4**<sup>[[3](https://www.rdkit.org/)]</sup> in order for them to pass the submission verification function.

The code to prepare the ligands in the **RDKit 2026.3.4**<sup>[[3](https://www.rdkit.org/)]</sup> and dock/redock them using the **CSD Python API 3.7.2**<sup>[[5](https://www.ccdc.cam.ac.uk/solutions/software/csd-python/)]</sup> has been provided in this repository.

During the exploratory data analysis, compounds with activity data in the **ChEMBL Database (ChEMBL 37)**<sup>[[7](https://www.ebi.ac.uk/chembl/)]</sup> were downloaded and prepared using code by Victoria-Mueñoz *et al.* **2026**.<sup>[[8](https://pubs.acs.org/jcisd8/article-abstract/66/2/812/5080169/SMARTDock-A-Toolkit-for-the-Automated-Development?redirectedFrom=fulltext)]</sup>

## Software

* Python 3.11.15<sup>[[6](http://www.python.org)]</sup>
* MOE 2022.02<sup>[[2](https://www.chemcomp.com/en/Products.htm)]</sup>.
* RDKit 2026.3.4<sup>[[3](https://www.rdkit.org/)]</sup>
* CCDC GOLD (CSD2020)<sup>[[4](https://www.ccdc.cam.ac.uk/solutions/software/gold/)]</sup>
* CSD Python API 3.7.2<sup>[[5](https://www.ccdc.cam.ac.uk/solutions/software/csd-python/)]</sup>
* SMARTDock<sup>[[8](https://github.com/kochgroup/smartdock)]</sup>

## References

[1] Ni, X., Marples, P.G., Godoy, A.S., Koekemoer, L., Aschenbrenner, J.C., Balcomb, B.H., Fairhead, M., Lithgo, R.M., Lee, A., Kenton, N., Thompson, W., Tomlinson, C.W.E., Wild, C., Winokan, M., Williams, E.P., Fearon, D., von Delft, F. To be published. **PDB 9RM6** https://www.rcsb.org/structure/9RM6

[2] Molecular Operating Environment (MOE), 2026.10 Chemical Computing Group ULC, 910-1010 Sherbrooke St. W., Montreal, QC H3A 2R7, **2026**.

[3] RDKit: Open-source cheminformatics. https://www.rdkit.org

[4] Jones, G., Willett, P., Glen, R. C., Leach, A. R., Taylor, R. Development and validation of a genetic algorithm for flexible docking. *J. Mol. Biol.*, **1997**, 267, 727-748. DOI: 10.1006/jmbi.1996.0897

[5] Sykes, R. A., Johnson, N. T., Kingsbury, C. J., Harter, J., Maloney, A. G. P., Sugden, I. J., Ward, S. C., Bruno, I. J., Adcock, S. A., Wood, P. A., McCabe, P., Moldovan, A. A., Atkinson, F., Giangreco, I., Cole, J. C. What has scripting ever done for us? The CSD Python application programming interface (API). *J. Appl. Cryst.*, **2024**, 57, 1235-1250. DOI: 10.1107/S1600576724005934

[6] van Rossum, G., Python tutorial, Technical Report CS-R9526, Centrum voor Wiskunde en Informatica (CWI), Amsterdam, May **1995**

[7] Zdrazil, B., Felix, E., Hunter, F., Manners, E. J., Blackshaw, J., Corbett, S., de Veij, M., Ioannidis, H., Lopez, D. M., Mosquera, J. F., Magarinos, M. P., Bosc, N., Arcila, R., Kizilören, T., Gaulton, A., Bento, A. P., Adasme, M. F., Monecke, P., Landrum, G. A., Leach, A. R. The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. *Nucleic Acids Res.* **2024**, 52(D1):D1180-D1192. doi: 10.1093/nar/gkad1004

[8] Victoria-Muñoz, F, Sanchez-Cruz, N., Koch, O. SMARTDock: A Toolkit for the Automated Development of Target-Specific Scoring Functions Using Bioactivity Data. *J. Chem. Inf. Model.*, **2026**, 66 (2): 812-819. https://doi.org/10.1021/acs.jcim.5c01490
