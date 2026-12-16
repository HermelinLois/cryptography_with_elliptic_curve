#pragma once

#include <gmp.h>
#include <array>
#include <cstddef>
#include <memory>
#include <ostream>
#include <string>

template <std::size_t N>
class BigInt {
private:
    std::array<mp_limb_t, N> mag_{};
    std::size_t used_size_{0};
    bool neg_sign_{false};

    template <std::size_t R, std::size_t A, std::size_t B>
    friend void abs_add(BigInt<R>& res, const BigInt<A>& lhs, const BigInt<B>& rhs);

    template <std::size_t R, std::size_t A, std::size_t B>
    friend void abs_sub(BigInt<R>& res, const BigInt<A>& lhs, const BigInt<B>& rhs);

    template <std::size_t R, std::size_t A, std::size_t B>
    friend void abs_mul(BigInt<R>& res, const BigInt<A>& lhs, const BigInt<B>& rhs);

    template <std::size_t Q, std::size_t R, std::size_t A, std::size_t B>
    friend void abs_div(BigInt<Q>& quo, BigInt<R>& rem, const BigInt<A>& lhs, const BigInt<B>& rhs);

    void trim();
    void clear();

public:
    BigInt() = default;
    BigInt(long value);
    BigInt(const mp_limb_t* src, const std::size_t n, const bool neg);
    BigInt(BigInt<N> &&src);

    template <std::size_t M>
    BigInt(const BigInt<M>& src);
    
    ~BigInt() = default;

    template <std::size_t M>
    BigInt<N>& operator=(const BigInt<M>& elmnt);
    
    template <std::size_t M>
    BigInt<N>& operator=(BigInt<M>&& elmnt) noexcept;


    bool is_zero() const noexcept { return used_size_ == 0 && !neg_sign_; }
    bool is_negative() const noexcept { return neg_sign_ && used_size_ > 0; }
    std::size_t size() const noexcept { return used_size_; }
    mp_limb_t* limbs() noexcept { return mag_.data(); }
    const mp_limb_t* limbs() const noexcept { return mag_.data(); }
};


template <std::size_t R, std::size_t A, std::size_t B>
static void add(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b);

template <std::size_t R, std::size_t A, std::size_t B>
static void sub(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b);

template <std::size_t R, std::size_t A, std::size_t B>
static void mul(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b);

template <std::size_t R, std::size_t A, std::size_t B>
static void mod(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b);

template <std::size_t R, std::size_t A, std::size_t B>
static void div(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b);

template <std::size_t A, std::size_t B>
static int abs_cmp(const BigInt<A>& a, const BigInt<B>& b) noexcept;

template <std::size_t A, std::size_t B>
static int cmp(const BigInt<A>& a, const BigInt<B>& b) noexcept;