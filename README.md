# RSA Breaker

A Python tool built for the CSE 548 (Advanced Computer Network Security) group assignment to crack RSA private keys and decrypt ciphertext for student pairs in the class.

Given each student's public key `(e, n)` and their partner's ciphertext `c`, the script factors `n` into primes `p` and `q`, computes the private key `d` via the Extended Euclidean Algorithm, and decrypts the plaintext using modular exponentiation.

---

## Files

| File | Role |
|---|---|
| `cse548_rsa_partners_updated.csv` | **Input** — student RSA public keys, ciphertext, and partner assignments |
| `RSA_Results_carmichaels.csv` | **Output** — same rows with `d` and `plaintext` filled in by the script |

---

## Setup

**Install dependencies:**
```bash
pip install -r requirements.txt
```

**Python version:** 3.9+ (requires `math.lcm`, introduced in 3.9)

---

## Input Format

The input CSV (`cse548_rsa_partners_updated.csv`) must have the following columns:

| Column | Description |
|---|---|
| `Student Name` | Full name of the student |
| `House` | Group/house number |
| `c` | Ciphertext encrypted by the student's partner (or `Absent`) |
| `n` | Student's RSA modulus |
| `e` | Student's public encryption exponent |
| `d` | Private key (filled in by the script; `?` in input) |
| `plaintext` | Decrypted message (filled in by the script; `?` in input) |
| `Partner` | Name of the current assigned partner |
| `Old Partner` | Original partner name (used to track corrected pairings) |

---

## Modes of Operation

The script has two modes controlled by the `from_file` flag at the top of the file.

### File Mode (`from_file = True`)

Reads all student pairs from the CSV, computes `d` and plaintext for every row where `plaintext` is `?`, and writes results to a new CSV.

```bash
python RSA_Breaker_v2.py
```

Output file is named automatically based on the totient method used:
- `RSA_Results_carmichaels.csv`
- `RSA_Results_eulers.csv`

Errors (absent partners, `c > n`, GCD failures) are printed to the console with the row number and entry details.

### Interactive Mode (`from_file = False`)

Prompts for manual input of `e`, `n`, and `c` and prints `d` and the decrypted message.

To use: set `from_file = False` at the top of the script, then run:
```bash
python RSA_Breaker_v2.py
```

You can also pre-populate the `e`, `n`, `c` lists in the source to process multiple entries at once without reading from a file.

---

## Configuration Flags

All flags are at the top of `RSA_Breaker_v2.py`:

| Flag | Default | Description |
|---|---|---|
| `print_flag` | `False` | Print detailed step-by-step working for each operation. Recommended only in interactive mode. |
| `from_file` | `True` | `True` = read from CSV; `False` = interactive/manual input |
| `use_carmichales_totient` | `True` | `True` = Carmichael's totient `lcm(p-1, q-1)`; `False` = Euler's totient `(p-1)(q-1)` |
| `enable_gcd_check` | `True` | Verify `gcd(e, totient) = 1` before running the Extended Euclidean Algorithm |
| `use_repeated_sq` | `False` | `False` = Square-and-Multiply; `True` = Repeated Squaring (Fermat's Little Theorem) |

---

## RSA Breaking Pipeline

For each student pair, the script performs the following steps:

### 1. Factor `n` into `p` and `q`
Starting from `floor(sqrt(n))` and working downward through odd numbers, finds the first divisor. This is a trial division approach suited to the small RSA values used in this assignment.

### 2. Compute the Totient
**Carmichael's totient** (default):
```
λ(n) = lcm(p - 1, q - 1)
```
**Euler's totient** (alternative):
```
φ(n) = (p - 1)(q - 1)
```

### 3. Find the Private Key `d` via Extended Euclidean Algorithm
Runs the tabular Extended Euclidean Algorithm on `(totient, e)` to find `d` such that:
```
e * d ≡ 1 (mod totient)
```
Optionally checks `gcd(e, totient) = 1` first. With `print_flag = True`, prints the full forward and backward pass table.

### 4. Decrypt the Ciphertext
Computes `m = c^d mod n` using one of two modular exponentiation methods:

**Square-and-Multiply** (default, `use_repeated_sq = False`):
Processes the binary representation of `d` left-to-right, squaring at each bit and multiplying when the bit is `1`.

**Repeated Squaring** (Fermat's Little Theorem, `use_repeated_sq = True`):
Pre-computes a table of `base^(2^i) mod n`, then combines entries corresponding to the set bits of `d`.

With `print_flag = True`, both methods print their intermediate steps.

---

## Additional Utilities

These functions are defined in the script but are not called in the main flow — they can be invoked manually for verification or debugging:

### `check_calculations(file_path)`
Re-encrypts every plaintext in an output CSV using the partner's public key and checks the result matches the original `c`. Reports any mismatches.

### `check_repeated_sq_implementation(base, pwr, n)`
Runs both modular exponentiation methods on the same inputs and checks that they produce the same result. Useful for verifying the repeated squaring implementation.

### `brute_force(base, n)`
Tries every exponent from `1` to `n-1` using Square-and-Multiply to find all values of `pwr` where `base^pwr mod n = 1499` (hardcoded target). Useful for discrete log experiments.

---

## Error Handling

The script detects and reports the following anomalies to the console during file-mode processing:

| Condition | Reported as |
|---|---|
| Partner marked `Absent` in ciphertext column | `Invalid. Partner Absent` |
| Ciphertext `c` exceeds modulus `n` | `Invalid c > n` |
| `gcd(e, totient) ≠ 1` | `GCD check failed` |

Rows with errors are printed with their 1-based row number (matching the CSV row) and the full entry for easy identification.

---

## Output

The output CSV has the same columns as the input, with `d` and `plaintext` filled in for all processable rows.
