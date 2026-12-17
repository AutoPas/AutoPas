# Particles

To plug AutoPas into your simulation, derive your particle class from `autopas::ParticleBase` (or the double-precision alias `autopas::ParticleBaseFP64`). See [Custom Applications](../userdoc/CustomApplications.md) for a step-by-step example.

## What You Need to Provide

| Requirement | Purpose |
| :--- | :--- |
| Inherit from `autopas::ParticleBaseFP64` | Provides position (`r`), velocity (`v`), force (`f`), particle `id`, and `OwnershipState` |
| `enum AttributeNames` *(optional, for SoA)* | Extend `ParticleBase::AttributeNames` if your functor reads/writes extra SoA arrays (e.g., `typeId`, `mass`, `charge`) |
| `get<attr>()` / `set<attr>()` *(optional, for SoA)* | Compile-time accessors used by AutoPas's SoA loaders and extractors |

---

## Base Particle Class

```{doxygenclass} autopas::ParticleBase
:members:
```

## Ownership States

```{doxygenenum} autopas::OwnershipState
```
