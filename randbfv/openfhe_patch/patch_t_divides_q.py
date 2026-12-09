#!/usr/bin/env python3
"""
Patch openfhe-development v1.5.0 so that BFVRNS works when the plaintext modulus t
divides the ciphertext modulus Q (simct-style limbs, e.g. q_0 = t^k).

Changes (each anchor must match exactly once, otherwise the script aborts):
  1. rns-cryptoparameters.h   : new member m_QDivtModq = [Q/t]_{q_i} and its getter.
  2. bfvrns-cryptoparameters.cpp:
       - [t^{-1}]_{q_i} is computed only when gcd(t, q_i) = 1 (stored as 0 otherwise;
         OpenFHE's ModInverse divides by zero on a non-unit).
       - m_QDivtModq is filled when t | Q (empty otherwise, i.e. stock behaviour).
  3. bfvrns-pke.cpp (Encrypt with sk / pk) and bfvrns-leveledshe.cpp (EvalAdd/EvalSub
     with a plaintext): when t | Q the plaintext is scaled by Delta = Q/t directly
     (pt.Times([Q/t]_{q_i})) instead of TimesQovert, which needs [t^{-1}]_{q_i}.

Usage: patch_t_divides_q.py <openfhe-development source root>
"""
import sys
from pathlib import Path

root = Path(sys.argv[1])


def patch(rel, old, new, count=1):
    path = root / rel
    src = path.read_text()
    n = src.count(old)
    if n != count:
        sys.exit(f"patch failed: {rel}: anchor matched {n}x, expected {count}")
    path.write_text(src.replace(old, new))


# 1. member + getter --------------------------------------------------------------
patch("src/pke/include/schemerns/rns-cryptoparameters.h",
      "    std::vector<NativeInteger> m_tInvModq;\n",
      "    std::vector<NativeInteger> m_tInvModq;\n"
      "    // [Q/t]_{q_i}; non-empty iff t divides Q (randbfv patch)\n"
      "    std::vector<NativeInteger> m_QDivtModq;\n")

patch("src/pke/include/schemerns/rns-cryptoparameters.h",
      "    const std::vector<NativeInteger>& GettInvModq() const {\n"
      "        return m_tInvModq;\n"
      "    }\n",
      "    const std::vector<NativeInteger>& GettInvModq() const {\n"
      "        return m_tInvModq;\n"
      "    }\n"
      "\n"
      "    /**\n"
      "   * [Q/t]_{q_i}, non-empty iff t divides Q (randbfv patch).\n"
      "   */\n"
      "    const std::vector<NativeInteger>& GetQDivtModq() const {\n"
      "        return m_QDivtModq;\n"
      "    }\n")

# 2. precompute -------------------------------------------------------------------
patch("src/pke/lib/scheme/bfvrns/bfvrns-cryptoparameters.cpp",
      "        m_tInvModq.emplace_back(t.ModInverse(p->GetModulus()));\n",
      "        // randbfv patch: t is not a unit modulo a limb that t divides\n"
      "        if (std::gcd(t.ConvertToInt<uint64_t>(), p->GetModulus().ConvertToInt<uint64_t>()) == 1)\n"
      "            m_tInvModq.emplace_back(t.ModInverse(p->GetModulus()));\n"
      "        else\n"
      "            m_tInvModq.emplace_back(NativeInteger(0));\n")

patch("src/pke/lib/scheme/bfvrns/bfvrns-cryptoparameters.cpp",
      "    const auto BarrettBase128Bit(BigInteger(1).LShiftEq(128));\n"
      "    for (const auto& p : paramsQ) {\n",
      "    // randbfv patch: Delta = Q/t is an integer when t | Q\n"
      "    m_QDivtModq.clear();\n"
      "    if (modulusQ.Mod(BigInteger(t.ConvertToInt())) == BigInteger(0)) {\n"
      "        BigInteger QDivt = modulusQ.DividedBy(BigInteger(t.ConvertToInt()));\n"
      "        for (const auto& p : paramsQ)\n"
      "            m_QDivtModq.emplace_back(QDivt.Mod(BigInteger(p->GetModulus())).ConvertToInt());\n"
      "    }\n"
      "\n"
      "    const auto BarrettBase128Bit(BigInteger(1).LShiftEq(128));\n"
      "    for (const auto& p : paramsQ) {\n")

patch("src/pke/lib/scheme/bfvrns/bfvrns-cryptoparameters.cpp",
      "#include \"scheme/bfvrns/bfvrns-cryptoparameters.h\"\n",
      "#include \"scheme/bfvrns/bfvrns-cryptoparameters.h\"\n\n#include <numeric>\n")

# 3. scaling by Delta ---------------------------------------------------------------
SCALE_PKE = ("    ptxt.TimesQovert(encParams, tInvModq, t, NegQModt, NegQModtPrecon);\n")
SCALE_PKE_NEW = (
    "    if (!cryptoParams->GetQDivtModq().empty()) {  // randbfv patch: t | Q\n"
    "        if (level != 0 || cryptoParams->GetEncryptionTechnique() == EXTENDED)\n"
    "            OPENFHE_THROW(\"t | Q is supported only for full-level STANDARD encryption\");\n"
    "        ptxt = ptxt.Times(cryptoParams->GetQDivtModq());\n"
    "    }\n"
    "    else {\n"
    "        ptxt.TimesQovert(encParams, tInvModq, t, NegQModt, NegQModtPrecon);\n"
    "    }\n")
patch("src/pke/lib/scheme/bfvrns/bfvrns-pke.cpp", SCALE_PKE, SCALE_PKE_NEW, count=2)

SCALE_SHE = ("    pt.TimesQovert(cryptoParams->GetElementParams(), tInvModq, t, NegQModt, NegQModtPrecon);\n")
SCALE_SHE_NEW = (
    "    if (!cryptoParams->GetQDivtModq().empty()) {  // randbfv patch: t | Q\n"
    "        if (level != 0)\n"
    "            OPENFHE_THROW(\"t | Q is supported only for full-level plaintexts\");\n"
    "        pt = pt.Times(cryptoParams->GetQDivtModq());\n"
    "    }\n"
    "    else {\n"
    "        pt.TimesQovert(cryptoParams->GetElementParams(), tInvModq, t, NegQModt, NegQModtPrecon);\n"
    "    }\n")
patch("src/pke/lib/scheme/bfvrns/bfvrns-leveledshe.cpp", SCALE_SHE, SCALE_SHE_NEW, count=2)

print("randbfv OpenFHE patch applied")
