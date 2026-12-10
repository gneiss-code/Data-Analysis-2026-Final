# Data-Analysis-2026-Final
Comparing Gutenberg–Richter Relationships Across Different Tectonic Settings

## Repository Structure

```text
Repository/
│
├── Code/
│   ├── A_Catalog_Preprocessing.m
│   ├── B_Catalog_Geographic_Filter.m
│   ├── C_Catalog_QC.m
│   ├── D_Mag_Filter.m
│   ├── E_Magnitude_Completeness.m
│   └── F_Gutenberg_Richter.m
│
├── Data/
│   ├── SoCal/
│   │   ├── Raw/
│   │   └── Processed/
│   ├── Japan/
│   │   ├── Raw/
│   │   └── Processed/
│   ├── Nepal/
│   │   ├── Raw/
│   │   └── Processed/
│   └── NewMadrid/
│       ├── Raw/
│       └── Processed/
│
└── Report/
    ├── QC/
    ├── Magnitude_Completeness/
    └── Gutenberg_Richter/
```

## Processing Workflow

The scripts are designed to be executed in the following order:

| Script | Description |
|---|---|
| `A_Catalog_Preprocessing.m` | Imports and combines raw earthquake catalogs, removes duplicate events, sorts events chronologically, and exports combined catalogs. |
| `B_Catalog_Geographic_Filter.m` | Applies geographic polygon boundaries to isolate earthquakes within each study region. |
| `C_Catalog_QC.m` | Evaluates catalog statistics, magnitude distributions, depth ranges, magnitude types, and annual earthquake counts. |
| `D_Mag_Filter.m` | Retains the dominant magnitude type for each region to improve consistency within individual catalogs. |
| `E_Magnitude_Completeness.m` | Estimates magnitude of completeness (\(M_c\)) using the Maximum Curvature (MAXC) and Goodness-of-Fit (GFT) methods. Includes b-value stability analysis. |
| `F_Gutenberg_Richter.m` | Calculates Gutenberg–Richter a- and b-values using maximum likelihood estimation and linear regression, and compares the resulting frequency-magnitude relationships. |
