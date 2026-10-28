"""PhreeqcRM chemistry engines, copied from ASRTM-PHREEQC (asrtm-phreeqc-public @ a152b91).

Layout (one module per source module; public entry is `asrtm_dg.engine`):
- engesgaard: EngesgaardPhreeqcRM (1D calcite-dolomite, from chemistry.py)
- exchange: CationExchangePhreeqcRM (from exchange_chemistry.py)
- equilibrium_2d: EquilibriumCalciteDolomite2DPhreeqcRM (from equilibrium_chemistry_2d.py)
- momas, momas_model: MomasEasyPhreeqcRM and EasyModel (from momas/chemistry.py, momas/model.py)
- case4: Case4Chemistry (from porosity/case4.py; needs ASRTM_CASE4_DATA)
PhreeqcRM is imported lazily inside the constructors.
"""
