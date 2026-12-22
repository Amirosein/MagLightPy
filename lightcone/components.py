import lightcone.constants as cst

_COMP_NAMES = {
    "halo": "Clusters",
    "sub": "Galaxies",
    "stars": "Stars",
    "bhs": "BHs",
}

_COMP_COLORS = {
    "halo": "#63206b",
    "sub": "#fd9d2f",
    "stars": "#f6f200",
    "bhs": "#007F86",
}

_CAT_FILES = {}

_HEADERS = {
    "halo": (
        "cluster",
        "ihal x_pix y_pix z_pix r_pix Mvir z_true z_obs M500 R500 Mstar500 "
        "Mgas500 T500 Lx500 Ysz500 M200 R200 Lx2500 flag",
        "ihal x y z vx vy vz Mvir Rvir z_true z_obs flag",
    ),
    "sub": (
        "galaxies",
        "isub x_pix y_pix z_pix r_pix vmax z_true z_obs Mstar sfr u  V  g  r  i  z  "
        "Y  J  H  K  L  M Age Z flag",
        "isub x y z vx vy vz vmax flag",
    ),
    "stars": (
        "stars",
        "ibs x_pix y_pix z_pix r_pix M Age Met z_true z_obs flag",
        "ibs x y z vx vy vz M Age Met z_true z_obs flag",
    ),
    "bhs": (
        "bhs",
        "ibh x_pix y_pix z_pix r_pix M Mdot z_true z_obs flag",
        "ibh x y z vx vy vz M Mdot z_true z_obs flag",
    ),
}

_BLOCKS = {
    "halo": [
        "NSUB",
        "FSUB",
        "MVIR",
        "RVIR",
        "M5CC",
        "R5CC",
        "MCRI",
        "RCRI",
        "MGAS",
        "MSTR",
        "TGAS",
        "LGAS",
        "YGAS",
    ],
    "sub": ["SPOS", "SVEL", "VMAX", "RHMS", "SLOB", "SMST", "SSFR", "SAGE", "SZ  "],
    "stars": ["POS ", "VEL ", "MASS", "AGE ", "Zs  ", "iM  "],
    "bhs": ["POS ", "VEL ", "BHMA", "BHMD"],
}
_PTYPES = {"halo": 0, "sub": 1, "stars": 4, "bhs": 5}
_IS_SNAP = {"halo": False, "sub": False, "stars": True, "bhs": True}

_FIELDS_NAMES = {
    "halo": {
        "fields": {
            "MVIR": "m_tophat200",
            "RVIR": "r_tophat200",
            "M5CC": "m500",
            "R5CC": "r500",
            "MCRI": "m200",
            "RCRI": "r200",
            "NSUB": "nsub",
            "FSUB": "first_sub",
        },
        "components": {
            "MGAS": {4: "mgas"},
            "MSTR": {4: "mstar"},
            "TGAS": {4: "t500"},
            "LGAS": {5: "lx2500", 4: "lx500"},
            "YGAS": {4: "ysz500"},
        },
    },
    "sub": {
        "fields": {
            "SPOS": "pos",
            "SVEL": "vel",
            "VMAX": "vmax",
            "RHMS": "rhms",
            "SLOB": "lum",
            "SMST": "mstar",
            "SSFR": "sfr",
            "SAGE": "age",
            "SZ  ": "metal",
        },
        "components": {},
    },
    "stars": {
        "fields": {
            "POS ": "pos",
            "VEL ": "vel",
            "MASS": "mass",
            "AGE ": "age",
            "Zs  ": "fmetal",
            "iM  ": "imass",
        },
        "components": {},
    },
    "bhs": {
        "fields": {
            "POS ": "pos",
            "VEL ": "vel",
            "BHMA": "mass",
            "BHMD": "mdot",
        },
        "components": {},
    },
}

_CAT_COLS = {
    # Each row is (data key, vector component or None, unit coefficient).
    "halo": {
        "dat": [
            ("ihal", None, 1),
            ("pos_pix", 0, 1),
            ("pos_pix", 1, 1),
            ("pos_pix", 2, 1),
            ("rad_pix", None, 1),
            ("m_tophat200", None, 1e10 / cst.h),
            ("z_cosmo", None, 1),
            ("redshift", None, 1),
            ("m500", None, 1e10),
            ("r500", None, 1),
            ("mstar", None, 1e10),
            ("mgas", None, 1e10),
            ("t500", None, 1),
            ("lx500", None, 1),
            ("ysz500", None, 1),
            ("m200", None, 1e10),
            ("r200", None, 1),
            ("lx2500", None, 1),
            ("flag", None, 1),
        ],
        "sim": [
            ("ihal", None, 1),
            ("pos", 0, 1),
            ("pos", 1, 1),
            ("pos", 2, 1),
            ("vel", 0, 1),
            ("vel", 1, 1),
            ("vel", 2, 1),
            ("m_tophat200", None, 1e10 / cst.h),
            ("r_tophat200", None, 1),
            ("z_cosmo", None, 1),
            ("redshift", None, 1),
            ("flag", None, 1),
        ],
    },
    "sub": {
        "dat": [
            ("isub", None, 1),
            ("pos_pix", 0, 1),
            ("pos_pix", 1, 1),
            ("pos_pix", 2, 1),
            ("rad_pix", None, 1),
            ("vmax", None, 1),
            ("z_cosmo", None, 1),
            ("redshift", None, 1),
            ("mstar", 4, 1e10),
            ("sfr", None, 1),
            *(("lum", component, 1) for component in range(12)),
            ("age", None, 1),
            ("metal", None, 1),
            ("flag", None, 1),
        ],
        "sim": [
            ("isub", None, 1),
            ("pos", 0, 1),
            ("pos", 1, 1),
            ("pos", 2, 1),
            ("vel", 0, 1),
            ("vel", 1, 1),
            ("vel", 2, 1),
            ("vmax", None, 1),
            ("flag", None, 1),
        ],
    },
    "stars": {
        "dat": [
            ("istar", None, 1),
            ("pos_pix", 0, 1),
            ("pos_pix", 1, 1),
            ("pos_pix", 2, 1),
            ("rad_pix", None, 1),
            ("mass", None, 1e10 / cst.h),
            ("age", None, 1),
            ("metal", None, 1),
            ("z_cosmo", None, 1),
            ("redshift", None, 1),
            ("flag", None, 1),
        ],
        "sim": [
            ("istar", None, 1),
            ("pos", 0, 1),
            ("pos", 1, 1),
            ("pos", 2, 1),
            ("vel", 0, 1),
            ("vel", 1, 1),
            ("vel", 2, 1),
            ("mass", None, 1e10 / cst.h),
            ("age", None, 1),
            ("metal", None, 1),
            ("z_cosmo", None, 1),
            ("redshift", None, 1),
            ("flag", None, 1),
        ],
    },
    "bhs": {
        "dat": [
            ("ibh", None, 1),
            ("pos_pix", 0, 1),
            ("pos_pix", 1, 1),
            ("pos_pix", 2, 1),
            ("rad_pix", None, 1),
            ("mass", None, 1e10 / cst.h),
            ("mdot", None, 1e10 / cst.h / cst.t_unit),
            ("z_cosmo", None, 1),
            ("redshift", None, 1),
            ("flag", None, 1),
        ],
        "sim": [
            ("ibh", None, 1),
            ("pos", 0, 1),
            ("pos", 1, 1),
            ("pos", 2, 1),
            ("vel", 0, 1),
            ("vel", 1, 1),
            ("vel", 2, 1),
            ("mass", None, 1e10 / cst.h),
            ("mdot", None, 1e10 / cst.h / cst.t_unit),
            ("z_cosmo", None, 1),
            ("redshift", None, 1),
            ("flag", None, 1),
        ],
    },
}
