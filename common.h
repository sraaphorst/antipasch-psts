#ifndef COMMON_H
#define COMMON_H

#include <stdint.h>

#define FALSE 0
#define TRUE 1

/* One bit per point; unsigned shifts are defined even for the top bit. */
typedef uint64_t point_bits_t;

static constexpr int point_bits = 64;

static inline int gbit(const point_bits_t value, const int pos) {
    return (int) ((value >> (point_bits - 1 - pos)) & UINT64_C(1));
}

static inline void set_bit(point_bits_t *value, const int pos, const int enabled) {
    const point_bits_t mask = UINT64_C(1) << (point_bits - 1 - pos);
    if (enabled)
        *value |= mask;
    else
        *value &= ~mask;
}

#define SBIT(value, pos, enabled) set_bit(&(value), (pos), (enabled))

#endif
