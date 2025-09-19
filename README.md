# Exploring simplifying heuristics and assessing their impact in Discrete Choice Experiments: a proof-of-principle

[[Paper]](#) *coming soon*

This repository contains the code to replicate the results from the paper *"Exploring simplifying heuristics and assessing their impact in Discrete Choice Experiments: a proof-of-principle"*.  

The study applies our heuristic framework to three published case studies:

1. Preferences for contributing to antibiotic resistance in Sweden ([link](https://doi.org/10.1016/j.ijantimicag.2020.106198))  
2. Birthcare provider preferences in the Netherlands ([link](https://doi.org/10.1371/journal.pone.0232098))  
3. Preferences for prostate cancer screening in the Netherlands ([link](https://doi.org/10.1038/bjc.2013.5))  

We also provide:  
- A practical interview guide for clinicians and researchers.  
- A rating instrument template for assessing heuristics in future studies.  

Both can be found in the `/templates` folder.  

---

## Data Availability

The original datasets are not distributed in this repository due to copyright and privacy considerations.  
They can be requested by contacting the authors of the respective studies linked above.

---

## Requirements
We used R 4.4.2 and [Apollo](http://www.apollochoicemodelling.com/index.html) 0.3.4 to estimate all models in the three case studies. The codebase is expected to be compatible with R 4.0.0 or higher.

You can download and install Apollo 0.3.4 with the following command:

``` r
install.packages("apollo", version="0.3.4")
```

---

## Usage

The codebase for modelling heuristics in the Random Utility Maximization (RUM) framework using Latent Class (LC) models can be found in the `/srs/antibiotic`, `/src/birthcare`, and `/src/prostate-cancer` folders.

In case you want to use the same models in your own work, you should follow the next steps:

1. Run the `RUM-LC.R` script to estimate the base model and determine the number of RUM classes.
2. Then, add a heuristic class to the RUM-LC model where all coefficients in the RUM classes are initialized with the estimates obtained from step 1 as the starting values of the estimation procedure (e.g., see `src/antibiotic/Heuristic-LCM_DomTreat.R`).

---

## Citation

For citations, please use:

```
MANUSCRIPT IS CURRENTLY UNDER REVIEW.
```

---

## License

This repository is released under the MIT License. See [LICENSE](https://github.com/nvrsmeele/heuristics/blob/main/LICENSE) for further details.