# DNA Sequence Peak Analyzer

This project provides a PyQt5-based GUI application for analyzing DNA sequences.  
It allows users to:
- Load sequence files (e.g., FASTA/GenBank) via **Biopython** (`SeqIO`)
- Detect peaks in data using **SciPy**
- Visualize results interactively using **Matplotlib**
- Interact through a user-friendly **PyQt5** interface

---

## 🚀 Installation

1. Make sure you have **Python 3.8+** installed (https://www.python.org/downloads/):
   ```bash
   python --version
2. Clone the repository with powershell (recommended):
    ```bash
    git clone https://github.com/GoncaloOlas/chromatogramming.git
    cd chromatogramming
3. Download the project through:
    https://github.com/GoncaloOlas/chromatogramming/archive/refs/heads/main.zip
4. Create and activate a virtual environment (recommended):
    ```bash
    python -m venv venv
    source venv/bin/activate   # on Linux/Mac
    venv\Scripts\activate      # on Windows
5. Install dependencies:
    ```bash
    pip install -r requirements.txt
6. Run application
    ```bash
    python main.py
