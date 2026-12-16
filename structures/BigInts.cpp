#include "BigInts.hpp"
#include <ostream>
#include <stdexcept>
#include <utility>
#include <vector>
#include <array>
#include <memory>
#include <string>
#include <gmp.h>

/* ============================
       PRIMITIVE FUNCTIONS 
============================ */

/**
 * @brief Adds the magnitudes of two BigInts without touching the sign.
 *
 * Computes |lhs| + |rhs| and stores the result in @p res. The sign of
 * @p res is left to the caller.
 *
 * @tparam R Size (in limbs) of the result.
 * @tparam A Size (in limbs) of lhs.
 * @tparam B Size (in limbs) of rhs.
 *
 * @param[out] res Result of the addition.
 * @param[in]  lhs First operand.
 * @param[in]  rhs Second operand.
 *
 * @pre  lhs.size() >= rhs.size() (required by mpn_add).
 * @pre  R >= max(A, B) + 1 (checked by static_assert).
 * @post res.size() <= lhs.size() + 1.
 */
template <std::size_t R, std::size_t A, std::size_t B>
void abs_add(BigInt<R>& res, const BigInt<A>& lhs, const BigInt<B>& rhs) {
    assert(lhs.size() >= rhs.size());  

    if (lhs.is_zero()) { res.reset(); return; }
    if (rhs.is_zero()) { res = lhs; return; }

    const std::size_t l_sz = lhs.size(), r_sz = rhs.size();
    const mp_limb_t carry = mpn_add(res.limbs(), lhs.limbs(), static_cast<mp_size_t>(l_sz), rhs.limbs(), static_cast<mp_size_t>(r_sz));

    res.data_[l_sz] = carry;
    res.used_size_ = l_sz + (carry != 0);
    res.trim()
}


/**
 * @brief Subtracts the magnitudes of two BigInts without touching the sign.
 *
 * Computes |lhs| - |rhs| and stores the result in @p res. The sign of
 * @p res is left to the caller.
 *
 * @tparam R Size (in limbs) of the result.
 * @tparam A Size (in limbs) of lhs.
 * @tparam B Size (in limbs) of rhs.
 *
 * @param[out] res Result of the subtraction.
 * @param[in]  lhs Minuend.
 * @param[in]  rhs Subtrahend.
 *
 * @pre  |lhs| >= |rhs| (required by mpn_sub).
 * @pre  R >= A (checked by static_assert).
 * @post res.size() <= lhs.size().
 */
template <std::size_t R, std::size_t A, std::size_t B>
void abs_sub(BigInt<R>& res, const BigInt<A>& lhs, const BigInt<B>& rhs) {
    assert(lhs.size() >= rhs.size());  

    if (lhs.is_zero()) { res.clear(); return; }
    if (rhs.is_zero()) { res = lhs; return; }

    const std::size_t l_sz = lhs.size(), r_sz = rhs.size();

    mpn_sub(res.limbs(), lhs.limbs(), static_cast<mp_size_t>(l_sz), rhs.limbs(), static_cast<mp_size_t>(r_sz));
    
    res.used_size_ = l_sz;
    res.trim()
}


/**
 * @brief Multiplies the magnitudes of two BigInts without touching the sign.
 *
 * Computes |lhs| * |rhs| and stores the result in @p res. The sign of
 * @p res is left to the caller.
 *
 * @tparam R Size (in limbs) of the result.
 * @tparam A Size (in limbs) of lhs.
 * @tparam B Size (in limbs) of rhs.
 *
 * @param[out] res Result of the multiplication.
 * @param[in]  lhs First factor.
 * @param[in]  rhs Second factor.
 *
 * @pre  R >= A + B (checked by static_assert).
 * @pre  @p res is a distinct object from @p lhs and @p rhs 
 * (GMP forbids any overlap for mpn_mul / mpn_sqr).
 * @post res.size() <= lhs.size() + rhs.size().
 */
template <std::size_t R, std::size_t A, std::size_t B>
void abs_mul(BigInt<R>& res, const BigInt<A>& lhs, const BigInt<B>& rhs) {
    assert(lhs.size() >= rhs.size());

    if (lhs.is_zero() || rhs.is_zero()) { res.clear(); return; }

    const std::size_t l_sz = lhs.size(), r_sz = rhs.size();

    if (abs_cmp(lhs, rhs) == 0) mpn_sqr(res.limbs(), lhs.limbs(), static_cast<mp_size_t>(l_sz));
    else mpn_mul(res.limbs(), lhs.limbs(), static_cast<mp_size_t>(l_sz), rhs.limbs(), static_cast<mp_size_t>(r_sz));

    res.used_size_ = l_sz + r_sz;
    res.trim();
}


/**
 * @brief Divides the magnitudes of two BigInts without touching the signs.
 *
 * Computes the truncated quotient and remainder of |lhs| / |rhs|
 * The signs of @p quo and @p rem are left to the caller.
 *
 * @tparam Q Size (in limbs) of the quotient.
 * @tparam R Size (in limbs) of the remainder.
 * @tparam A Size (in limbs) of lhs.
 * @tparam B Size (in limbs) of rhs.
 *
 * @param[out] quo Quotient of the division.
 * @param[out] rem Remainder of the division.
 * @param[in]  lhs Dividend.
 * @param[in]  rhs Divisor.
 *
 * @pre  rhs is not zero.
 * @pre  Q >= A and R >= B (checked by static_assert).
 * @pre  @p quo, @p rem, @p lhs and @p rhs are four distinct objects
 *       (GMP forbids any overlap for mpn_tdiv_qr).
 * @post quo.size() <= max(lhs.size() - rhs.size() + 1, 0) and rem.size() <= rhs.size().
 */
template <std::size_t Q, std::size_t R, std::size_t A, std::size_t B>
void abs_div(BigInt<Q>& quo, BigInt<R>& rem, const BigInt<A>& lhs, const BigInt<B>& rhs) {
    assert(!rhs.is_zero());

    if (lhs.is_zero()) { quo.clear(); rem.clear(); return; }

    const std::size_t l_sz = lhs.size(), r_sz = rhs.size();

    if (l_sz < r_sz) {
        quo.clear();
        mpn_copyi(rem.limbs(), lhs.limbs(), static_cast<mp_size_t>(l_sz));
        rem.used_size_ = l_sz;
        rem.trim();
        return;
    }

    mpn_tdiv_qr(quo.limbs(), rem.limbs(), 0, lhs.limbs(), static_cast<mp_size_t>(l_sz), rhs.limbs(), static_cast<mp_size_t>(r_sz));

    quo.used_size_ = l_sz - r_sz + 1;
    rem.used_size_ = r_sz;
    quo.trim();
    rem.trim();
}


/**
 * @brief Compares the magnitudes of two BigInts (signs are ignored).
 *
 * @tparam A Size (in limbs) of a.
 * @tparam B Size (in limbs) of b.
 *
 * @param[in] a First operand.
 * @param[in] b Second operand.
 *
 * @return -1 if |a| < |b|, 0 if |a| == |b|, 1 if |a| > |b|.
 *
 * @pre  Both operands are trimmed (no leading zero limbs).
 */
template <std::size_t A, std::size_t B>
static int abs_cmp(const BigInt<A>& a, const BigInt<B>& b) noexcept {
    const std::size_t a_sz = a.size(), b_sz = b.size();

    if (a_sz != b_sz) return (a_sz > b_sz) ? 1 : -1;
    if (a_sz == 0) return 0;

    const int c = mpn_cmp(a.limbs(), b.limbs(), static_cast<mp_size_t>(a_sz));
    return (c > 0) - (c < 0);
}


/* ============================
            FUNCTIONS 
============================ */

/**
 * @brief Determine the number of register used toi stock an element
 */
template <std::size_t N>
void BigInt<N>::trim() noexcept {
    const mp_limb_t* data = this->limbs();
    std::size_t& size = this->used_size_;
    while (size > 0 && data[size-1] == 0) size--;
    
    if (size == 0) this->neg_sign_=false;
}


/**
 * @brief Resets the instance to the canonical zero state ('used_size_ == 0',
 *        'neg_sign_ == false') in constant time without modifying 'mag_'.
 */
template <std::size_t N>
void BigInt<N>::clear() noexcept {
    this->used_size_ = 0;
    this->neg_sign_ = false;
}


/**
 * @brief Converts the 'BigInt' magnitude and sign into a string representation
 *        in the given base ('2 <= base <= 16').
 *
 * @param[in] base Base used for conversion (defaults to '16' in the declaration).
 *
 * @return String representation of the number (with leading ''-'' if negative).
 *
 * @pre '2 <= base <= 16' and 'used_size_ <= N'.
 */

 /*
template <std::size_t N>
std::string BigInt<N>::to_string(int base) const {
    assert(base >= 2 && base <= 16);

    const std::size_t used_limbs = this->used_size_;
    if (used_limbs == 0) return "0";

    static constexpr char USABLE_CHARS[] = "0123456789abcdef";

    std::array<mp_limb_t, N+1> tmp{};
    mpn_copyi(tmp.data(), this->limbs(), used_limbs);

    unsigned char buf[used_limbs];
    const size_t len_digit = mpn_sizeinbase(tmp.data(), static_cast<mp_size_t>(used_limbs), base); 
    std::size_t len = mpn_get_str(buf, base, tmp.limbs(), static_cast<mp_size_t>(used_limbs));

    std::string out;
    if (this->is_negative()) out.pushback("-")
    for (std::size_t i = 0; i < len; ++i) out.push_back(USABLE_CHARS[static_cast<unsigned char>(buf[i])]);
    return out;
}
*/

/**
 * @brief Computes the signed sum 'res = a + b' using magnitude comparison and
 *        absolute addition/subtraction, normalizing zero to '+0'.
 *
 * @tparam R Limb capacity of the destination 'BigInt'.
 * @tparam A Limb capacity of the first operand 'a'.
 * @tparam B Limb capacity of the second operand 'b'.
 *
 * @param[out] res Destination 'BigInt' receiving the sum.
 * @param[in]  a   First operand.
 * @param[in]  b   Second operand.
 *
 * @pre 'res' must have sufficient limb capacity 'R' for the resulting magnitude.
 */
template <std::size_t R, std::size_t A, std::size_t B>
static void add(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b) {
    const int mag_cmp = abs_cmp(a, b);
    bool sign = false;

    if (mag_cmp > 0) {
        if (a.neg_sign_ == b.neg_sign_) abs_add(res, a, b);
        else abs_sub(res, a, b);
        sign = a.neg_sign_;
    } 
    
    else if (mag_cmp < 0) {
        if (b.neg_sign_ == a.neg_sign_) abs_add(res, b, a);
        else abs_sub(res, b, a);
        sign = b.neg_sign_;
    } 
    
    else {
        if (a.neg_sign_ == b.neg_sign_) {
            abs_add(res, a, b);
            sign = a.neg_sign_;
        } 
        
        else { res.clear(); return; }
    }

    res.neg_sign_ = res.is_zero() ? false : sign;
}


/**
 * @brief Computes the signed difference 'res = a - b' using magnitude comparison
 *        and absolute addition/subtraction, normalizing zero to '+0'.
 *
 * @tparam R Limb capacity of the destination 'BigInt'.
 * @tparam A Limb capacity of the minuend 'a'.
 * @tparam B Limb capacity of the subtrahend 'b'.
 *
 * @param[out] res Destination 'BigInt' receiving the difference.
 * @param[in]  a   Minuend operand.
 * @param[in]  b   Subtrahend operand.
 *
 * @pre 'res' must have sufficient limb capacity 'R' for the resulting magnitude.
 */
template <std::size_t R, std::size_t A, std::size_t B>
static void sub(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b) {
    const int mag_cmp = abs_cmp(a, b);
    bool sign = false;

    if (a.neg_sign_ == b.neg_sign_) {
        if (mag_cmp > 0) { abs_sub(res, a, b); sign = a.neg_sign_; } 
        else if (mag_cmp < 0) { abs_sub(res, b, a); sign = !b.neg_sign_;}
        else { res.clear(); return; }
    } 
    
    else {
        if (mag_cmp >= 0) abs_add(res, a, b);
        else abs_add(res, b, a);
        sign = a.neg_sign_;
    }

    res.neg_sign_ = res.is_zero() ? false : sign;
}


/**
 * @brief Computes the signed product 'res = a * b' using magnitude
 *        multiplication and XOR sign rule, normalizing zero to '+0'.
 *
 * @tparam R Limb capacity of the destination 'BigInt'.
 * @tparam A Limb capacity of the first operand 'a'.
 * @tparam B Limb capacity of the second operand 'b'.
 *
 * @param[out] res Destination 'BigInt' receiving the product.
 * @param[in]  a   First operand.
 * @param[in]  b   Second operand.
 *
 * @pre 'res' must have sufficient limb capacity 'R' ('R >= a.size() + b.size()').
 */
template <std::size_t R, std::size_t A, std::size_t B>
static void mul(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b) {
    const bool a_is_larger = (abs_cmp(a, b) > 0);

    if (a_is_larger) abs_mul(res, a, b);
    else abs_mul(res, b, a);

    res.neg_sign_ = res.is_zero() ? false : (a.neg_sign_ != b.neg_sign_);
}


/**
 * @brief Computes the remainder 'res = a mod b' (truncated division sign convention,
 *        matching the sign of dividend 'a' when non-zero).
 *
 * @tparam R Limb capacity of the destination remainder 'BigInt'.
 * @tparam A Limb capacity of the dividend 'a'.
 * @tparam B Limb capacity of the divisor 'b'.
 *
 * @param[out] res Destination 'BigInt' receiving the remainder.
 * @param[in]  a   Dividend operand.
 * @param[in]  b   Divisor operand.
 *
 * @pre '!b.is_zero()', and 'res' must have sufficient limb capacity 'R' for the remainder.
 */
template <std::size_t R, std::size_t A, std::size_t B>
static void mod(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b) {
    assert(!b.is_zero());

    if (a.is_zero()) { res.clear(); return; }

    if (abs_cmp(a, b) < 0) {
        res = a;
        return;
    }

    constexpr std::size_t Q = (A >= B) ? (A - B + 1) : 1;
    BigInt<Q> q;
    abs_div(q, res, a, b);
    
    res.neg_sign_ = res.is_zero() ? false : a.neg_sign_;
}


/**
 * @brief Computes the truncated integer quotient 'res = a / b' using magnitude
 *        division and XOR sign rule, normalizing zero to '+0'.
 *
 * @tparam R Limb capacity of the destination quotient 'BigInt'.
 * @tparam A Limb capacity of the dividend 'a'.
 * @tparam B Limb capacity of the divisor 'b'.
 *
 * @param[out] res Destination 'BigInt' receiving the quotient.
 * @param[in]  a   Dividend operand.
 * @param[in]  b   Divisor operand.
 *
 * @pre '!b.is_zero()', and 'res' must have sufficient limb capacity 'R' for the quotient.
 */
template <std::size_t R, std::size_t A, std::size_t B>
static void div(BigInt<R>& res, const BigInt<A>& a, const BigInt<B>& b) {
    assert(!b.is_zero());

    if (abs_cmp(a, b) < 0) { res.clear(); return; }

    BigInt<B> r;
    abs_div(res, r, a, b);
    res.neg_sign_ = res.is_zero() ? false : (a.neg_sign_ != b.neg_sign_);
}

/**
 * @brief Compares the signed values of 'a' and 'b' using sign and magnitude
 *        comparison ('abs_cmp').
 *
 * @tparam A Limb capacity of the first operand 'a'.
 * @tparam B Limb capacity of the second operand 'b'.
 *
 * @param[in] a First operand.
 * @param[in] b Second operand.
 *
 * @return Negative value if 'a < b', '0' if 'a == b', positive value if 'a > b'.
 */
template <std::size_t A, std::size_t B>
static int cmp(const BigInt<A>& a, const BigInt<B>& b) noexcept {
    const bool a_neg = a.is_negative();
    const bool b_neg = b.is_negative();

    if (a_neg != b_neg) return a_neg ? -1 : 1;

    const int mag_cmp = abs_cmp(a, b);
    return a_neg ? -mag_cmp : mag_cmp;
}

/* ============================
   CONSTRUCTORS & DESTRUCTOR 
============================ */

template <std::size_t N>
BigInt<N>::BigInt(long value) {
    assert(N*sizeof(mp_limb_t) >= sizeof(long));

    if (value == 0) return;

    neg_sign_ = (value < 0);
    ULong abs_val = static_cast<unsigned long>(value);
    if (neg_sign_) abs_val = -abs_val;

    constexpr std::size_t limb_bits = sizeof(mp_limb_t) * 8;
    constexpr std::size_t val_bits = sizeof(unsigned long) * 8;
    constexpr std::size_t in_size = (val_bits + limb_bits - 1) / limb_bits;

    mp_limb_t* data = mag_.data();
    for (std::size_t i = 0; i < in_size; i++) {
        data[i] = static_cast<mp_limb_t>(abs_val);
        abs_val = (abs_val >> (limb_bits - 1)) >> 1;
    }

    used_size_ = in_size;
    trim();
}


template <std::size_t N>
BigInt<N>::BigInt(const mp_limb_t* src, const std::size_t n, const bool neg) {
    assert(N >= n);
    if (src == nullptr || n == 0) return;

    neg_sign_ = neg;
    used_size_ = n;

    mpn_copyi(limbs(), src, static_cast<mp_size_t>(size));
    trim();
}

template <std::size_t N>
template <std::size_t M>
BigInt<N>::BigInt(const BigInt<M>& src) {
    constexpr std::size_t size = min(N, M);
    if (size == 0) return;

    neg_sign_ = src.neg_sign_;
    mpn_copyi(limbs(), src.limbs(), static_cast<mp_size_t>(size));
    trim();
}

template <std::size_t N>
BigInt<N>::BigInt(BigInt<N>&& src) {
    used_size_ = src.used_size_;
    neg_sign_  = src.neg_sign_;

    mpn_copyi(limbs(), src.limbs(), static_cast<mp_size_t>(used_size_));

    trim();
    src.reset();
}
