#pragma once

#include <array>
#include <cstdint>
#include <vector>
#include <string>
#include <fstream>

constexpr uint16_t Q = 3329;
constexpr int N = 256;
constexpr int KYBER_K = 2;
constexpr int ETA1 = 3;
constexpr int ETA2 = 2;

struct Poly {
    std::array<uint16_t, N> coeffs{};

    Poly operator+(const Poly& o) const;
    Poly operator-(const Poly& o) const;
    Poly operator*(const Poly& o) const;
    Poly scalar(int s) const;
};
struct PublicKey {
    Poly A[KYBER_K][KYBER_K];
    Poly t[KYBER_K];
};

struct SecretKey {
    Poly s[KYBER_K];
    Poly e[KYBER_K];
    Poly pk_hash[1];
};

struct Ciphertext {
    Poly v;
    Poly u;
};
void ntt(Poly& p);
void invntt(Poly& p);
Poly sample_cbd(uint32_t seed);
Poly sample_uniform(uint32_t seed);
Poly compress(const Poly& p, int bits);
Poly decompress(const Poly& p, int bits);
Poly encode_message(uint32_t msg);
uint32_t decode_message(const Poly& p);
void gen_matrix(Poly A[KYBER_K][KYBER_K], uint32_t seed);
void keygen(PublicKey& pk, SecretKey& sk, uint32_t seed);
Ciphertext encapsulate(const PublicKey& pk, uint32_t seed);
uint32_t decapsulate(const Ciphertext& ct, const SecretKey& sk);
std::vector<uint8_t> read_file(const std::string& path);
void write_file(const std::string& path, const std::vector<uint8_t>& data);
std::string strip_extension(const std::string& path);
bool is_already_encrypted(const std::string& path);
void encrypt_file(const std::string& input_path, const std::string& output_path);
void decrypt_file(const std::string& input_path, const std::string& output_path);
