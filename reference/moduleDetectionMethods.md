# Retrieve Available Module Detection Methods

Returns a structured list of available module detection methods and
their associated parameters. Each entry defines an approach used for
detecting protein modules.

## Usage

``` r
moduleDetectionMethods()
```

## Value

A named list where each element corresponds to a module detection
method. Each element is itself a list with components:

- `func`:

  A function object implementing the method.

- `params`:

  List of default parameters for tuning.

- `input_type`:

  Character string describing the expected input data type.

- `tolerate_NA`:

  A logical value indicating whether the method handles missing values
  (`NA`).

## Details

This function provides supported module detection algorithms within the
package.
