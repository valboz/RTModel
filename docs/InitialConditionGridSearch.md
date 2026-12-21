# Initial Condition Grid Search
In addition to the parameter space exploration methods included in the `InitCond` and `ModelSelector` modules, there is an optional grid search module that can be used to provide initial conditions in place of or in addition to the standard approach. This module is called after the `InitCond` and before `Levmar`. The grid search is based on the initial condition grid search (ICGS) approach described in [Bennett 2010](https://scixplorer.org/abs/2010ApJ...716.1408B/abstract), where the chi2 of each model in the grid is evaluated, but optimization is only performed on the best initial conditions on the grid. This method was designed to be effective for low mass planetary microlensing events but could be used for any model class in RTModel. An example notebook and simulated Roman event are provided in `jupyter` and `events`.

## The `ICGS` Module
This module can be called with the method `ICGS()`

```
import RTModel
grid_file_path_ = "put_your_path_here"
event_path_ = "put_your_event_path_here"
rtm = RTModel.RTModel(event_path_)
rtm.config_ICGS(grid_file_path=grid_file_path_)
rtm.Reader()
rtm.InitCond()
rtm.launch_fits("PS")
rtm.ModelSelector("PS")
rtm.ICGS()
rtm.launch_fits("LS")
```

The ICGS can also be used with the `run()` method. In either case, `config_ICGS()` must be called.

```
import RTModel
grid_file_path_ = "put_your_path_here"
event_path_ = "put_your_event_path_here"
rtm = RTModel.RTModel(event_path_)
rtm.config_ICGS(grid_file_path = grid_file_path_)
rtm.run()
```



In addition to calling the `Reader` and `InitCond` modules, this code configures the initial condition grid search code with `config_ICGS()` and runs it for the LS model search in addition to the standard binary lens initial conditions produced by RTModel's template search. 

The `ICGS` module creates the following files in a directory called `GridOuputs`. This directory is deleted by default in the end of run cleanup. :
- `{modeltype}ICGSbest_models.csv`: a csv containing the inital conditions selected from the grid. The file name starts with the model category the grid was run on, e.g, `LSICGSbest_models.csv`.
- `{modeltype}ICGS.pq`: a parquet file containing the model parameters and chi squared for every model on the grid. Parquet is used rather than an ASCII format because the grid files can be quite large.
- The resulting inital conditions are also added to the RTModel initial conditions file (e.g, `LSInitConds.txt`). They can be appended to the initial conditions created by the `InitCond()` module or can overwrite them (see below)
- Finally, the full grid json file (described below) is printed. 

## Defining the Grid
The ICGS works best when the parameters for a simpler model can be well defined. For example, if the PS fit returns relatively accurate parameters, the LS initial condition grid search can scan over `s`, `q`, and `alpha`, perturbatively searching for good solutions while holding the single lens parameters fixed. The user can tell the module which parameters to scan and which to hold fixed by providing it with a JSON file. A very sparse example of such a file for the LS model class is displayed below. Examples of denser grids can be found in the directory [`grid_dictionaries`](../RTModel/icgs/grid_dictionaries).

```
{"modelcode": "LS",
"grid1": {
  "s":[0.9, 1.00,1.1],
  "q":[1.0e-06,  1.0e-05, 1.0e-04, 1.0e-03, 1.0e-02],
  "u0":[],
  "alpha":[-3.15 ,  0.0,  3.15],
  "rho":[0.001],
  "tE":[],
  "t0":[],
  "chi2:[]
  "parallax_sign": [1]
  },
}
```
The user may provide multiple grids for `RTModel` to search over. This is useful for exploring degenerate regions of parameter space, including +/- $u0$ solutions when parallax is included. Each grid is represented by a sub-dictionary in the grid JSON file. Within each grid, every key corresponds to a different model parameter. A parameter list with multiple values is scanned over in the grid search, and a list with only one value value is held fixed in the grid search. An empty list indicates that RTModel should find the parameter from the earlier RTModel fits performed for a simpler model. For example, for the LS category, setting `"tE" = []` means the code will find the best fitting PS model from the PS fitting process and use it's Einstein timescale. Additionally, the code will add the chi squared of this model to the dictionary so the chi squared improvement of the searched grid models can be computed later. If you specify every parameter in the grid dictionary, you should also provide this chi2 in the dictionary. Finally, there is an optional keyword called `"parallax_sign"`, which is used to tell `RTModel` whether the retrieved predecessor model should be taken from a positive or negative `u0` model. An example file is provided below where multiple grids are used for a model with parallax.

```
{"modelcode": "LX",
"u0_plus": {
  "s":[0.9, 1.00,1.1],
  "q":[1.0e-06,  1.0e-05, 1.0e-04, 1.0e-03, 1.0e-02],
  "u0":[],
  "alpha":[-3.15 ,  0.0,  3.15],
  "rho":[0.001],
  "tE":[],
  "t0":[],
  "piN":[],
  "piE":[],
  "chi2:[],
  "parallax_sign": [1]
  },
  
  "u0_minus": {
  "s":[0.9, 1.00,1.1],
  "q":[1.0e-06,  1.0e-05, 1.0e-04, 1.0e-03, 1.0e-02],
  "u0":[],
  "alpha":[-3.15 ,  0.0,  3.15],
  "rho":[0.001],
  "tE":[],
  "t0":[],
  "piN":[],
  "piE":[],
  "chi2:[],
  "parallax_sign": [-1]
  }
}
```



Currently, support is only provided for retrieving fixed values from the PS and PX fits for LS and LX searches, respectively, but support will be added in the future for triple lens models. Additionally, the code for this parameter retrieval is written in the class [`FindFixedParameters()`](../RTModel/icgs/icgs_helpers.py#L7). Interested users can add a method for any of the model categories in  `RTModel` and recompile the code. 

## Selection of Initial Conditions
After running the grid search, the `ICGS` module uses the class [`SelectInitConds()`](../RTModel/icgs/icgs_helpers.py#L111). This class currently has methods defined for retrieving the best initial conditions from the LS and LX grid searches. The user can define their own methods for other model categories, and in the future we will add support for more categories. For LS and LX, the 20 best fitting models are selected, but repeats of the same `q` and `s` values with different values of `alpha` are ignored so that multiple solutions can be found.

## Options

For the calculation of lightcurves and their  chi squared, the `ICGS` module uses the same options provided to `LevMar`. Users may refer to [Fitting.md](Fitting.md).

Additional options to control the grid search can be provided to the `config_ICGS` function. These options and their default values are enumerated below.
- `grid_dictionary = None`: a python grid dictionary which can be provided instead of a path to a JSON file.
- `grid_file_path = None`: a path to the grid JSON file. The default for both grid dictionary parameters is `None`, meaning that running RTModel without calling `config_ICGS()` and providing one of the two options will skip the ICGS. This is the default behavior of RTModel.
- `Tol = 0.01`, `RelTol = 0.001`: allows the user to control the `VBMicrolensing` accuracy parameters. This is currently not implemented in `Levmar` and should be used with caution.
- `overwrite = False`: Controls whether the module overwrites the initial conditions provided by the `InitCond` module (`True`) or appends to them (`False`).
