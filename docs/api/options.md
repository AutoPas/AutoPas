# Options & Configuration

Algorithmic dimensions and tuning settings are represented as strongly-typed option classes derived from `autopas::Option<T>` (providing `to_string()`, `parseOptionExact()`, `getAllOptions()`, and `getMostOptions()`). Click any option below to inspect its valid `enum Value` choices.

## Algorithm & Layout Options

::::{dropdown} ContainerOption — Particle storage containers
:open:

```{doxygenenum} autopas::options::ContainerOption::Value
```
::::

::::{dropdown} TraversalOption — Parallel cell & neighbor-list traversals

```{doxygenenum} autopas::options::TraversalOption::Value
```
::::

::::{dropdown} DataLayoutOption — AoS vs. SoA data layouts

```{doxygenenum} autopas::options::DataLayoutOption::Value
```
::::

::::{dropdown} Newton3Option — Newton's third law optimization

```{doxygenenum} autopas::options::Newton3Option::Value
```
::::

::::{dropdown} InteractionTypeOption — Pairwise vs. triwise interactions

```{doxygenenum} autopas::options::InteractionTypeOption::Value
```
::::

::::{dropdown} LoadEstimatorOption — Load estimators for balanced traversals

```{doxygenenum} autopas::LoadEstimatorOption::Value
```
::::

::::{dropdown} VectorizationPatternOption — SIMD register tiling patterns

```{doxygenenum} autopas::options::VectorizationPatternOption::Value
```
::::

## Auto-Tuning & Iteration Options

::::{dropdown} TuningStrategyOption — Search-space filtering & prediction strategies

```{doxygenenum} autopas::options::TuningStrategyOption::Value
```
::::

::::{dropdown} TuningMetricOption — Runtime vs. energy optimization target

```{doxygenenum} autopas::TuningMetricOption::Value
```
::::

::::{dropdown} EnergySensorOption — Hardware energy measurement backend

```{doxygenenum} autopas::EnergySensorOption::Value
```
::::

::::{dropdown} SelectorStrategyOption — Reduction across tuning samples

```{doxygenenum} autopas::options::SelectorStrategyOption::Value
```
::::

::::{dropdown} ExtrapolationMethodOption — Predictive tuning extrapolation

```{doxygenenum} autopas::options::ExtrapolationMethodOption::Value
```
::::

::::{dropdown} IteratorBehavior — Owned, halo, and dummy particle filtering

```{doxygenenum} autopas::options::IteratorBehavior::Value
```
::::

## Concrete Configuration Tuple

```{doxygenclass} autopas::Configuration
:members:
```
