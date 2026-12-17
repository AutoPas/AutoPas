# Configuration Options

AutoPas represents algorithmic choices and tuning settings as strongly-typed option classes derived from `autopas::Option<T>` (providing `to_string()`, `parseOptionExact()`, `getAllOptions()`, and `getMostOptions()`).

The subpages below list the **valid enum values** for each option without repeating shared `Option<T>` helper boilerplate.

## `autopas::Configuration`

Represents one concrete algorithmic configuration selected or evaluated by AutoPas's auto-tuner.

```{doxygenclass} autopas::Configuration
:members:
```

```{toctree}
:maxdepth: 2

algorithms
tuning
```
