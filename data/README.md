# Data

The data are **not included** in this repository. They come from KACL20, a long-term
follow-up study of anterior cruciate ligament (ACL) injury carried out at Umeå
University, Sweden (Hébert-Losier et al., 2015).

To run the code, place the data file here as:

```
data/Data91_f0_hip_foot_knee.RData
```

## Expected content

| Object | Type | Size | Content |
| --- | --- | --- | --- |
| `i.f0.hip` | array | 148 × 91 × 3 | Hip angles |
| `i.f0.knee` | array | 148 × 91 × 3 | Knee angles |
| `i.f0.foot` | array | 148 × 91 × 3 | Foot angles |
| `group` | integer | 91 | Clinical group: 1 = ACLR, 2 = ACLPT, 3 = CTRL |

- First dimension: 148 instants of normalised time; take-off at instant 50 and touch-down at instant 99.
- Second dimension: 91 participants (27 ACLR, 35 ACLPT, 29 CTRL).
- Third dimension: the three angles, in the order flexion–extension, abduction–adduction,
  internal–external rotation.

ACLR: reconstructive surgery and physiotherapy. ACLPT: physiotherapy only.
CTRL: controls with no knee injury.
