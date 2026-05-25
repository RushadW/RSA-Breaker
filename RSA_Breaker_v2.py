from math import lcm, gcd, log2, floor
from pandas import read_csv, DataFrame
'''
############
Flags to use for using the program
print_flag: Show messages including steps to get to the answer (Recommended to set to False when from_file is True)
from_file: Use csv as input (Check path before using)
use_carmichaels_totient = Set True to use Carmichael's totient. Set False to use Euler's totient
enable_gcd_check = Perform gcd check before performing the extended euclidian algorithm
use_repeated_sq = Set True to use Repeated Squaring method for modular exponentiation;
                      False for Sqaure and Multiply
############
'''
print_flag = False
from_file = True
use_carmichaels_totient = True
enable_gcd_check = True
use_repeated_sq = False

# Column indices for cse548_rsa_partners_updated.csv
COL_NAME        = 0
COL_HOUSE       = 1
COL_C           = 2
COL_N           = 3
COL_E           = 4
COL_D           = 5
COL_PLAINTEXT   = 6
COL_PARTNER     = 7
COL_OLD_PARTNER = 8

def factor_n_to_p_q(n):
    p, q = 0, 0
    i = int(n**0.5)
    if i % 2 == 0:
        i -= 1
    while i >= 0:
        if n % i == 0:
            p = i
            q = n // i
            if print_flag:
                print(f"P is {p}")
                print(f"Q is {q}")
            break
        i -= 2
    return p, q

def carmichaels_totient(p, q):
    totient = lcm(p-1, q-1)
    if print_flag:
        print(f"Carmichael's Totient is: {totient}\n")
    return totient

def eulers_totient(p, q):
    totient = (p-1) * (q-1)
    if print_flag:
        print(f"Euler's Totient is: {totient}\n")
    return totient

def print_table(message, table):
    if print_flag:
        print(message)
        table_str = 'a\tq\ty\n'
        for t in table:
            for i in range(len(t)):
                table_str += str(t[i]) + "\t"
            table_str += "\n"
        print(table_str)

def tabular_extended_euclidian_algo(p, q, e):
    # Each entry in table is [a, q, y]
    if print_flag:
        print("\nPerforming Extended Euclidian Algorithm:\n")

    totient = carmichaels_totient(p,q) if use_carmichaels_totient else eulers_totient(p,q)
    gcd_check = True

    if enable_gcd_check:
        if print_flag:
            print(f"Checking if gcd(e, totient) = 1")
        gcd_val = gcd(e, totient)
        gcd_check = gcd_val == 1
        if print_flag:
            result_str = "Passed" if gcd_check else "Failed"
            print(f"{result_str}. gcd({e}, {totient}) is {gcd_val}")

    table = [[totient, '-'], [e]]
    a, q, y = 1, 1, 1
    i = 1
    mod = 0
    while a != 0:
        q = table[i - 1][0] // table[i][0]
        a = table[i - 1][0] % table[i][0]
        table[i].append(q)
        table.append([a])
        i += 1

    print_table("\nSteps for forward are as follows:\n", table)
    table[-2].append(0)
    table[-3].append(1)

    i = -4 # Start adding from the 3rd last index
    while len(table) + i != -1:
        y = (table[i + 1][1] * table[i + 1][2]) + table[i + 2][2]
        table[i].append(y)
        i -= 1
    print_table("Starting backwards step:\n", table)

    part_1, part_2, part_3, part_4 = \
    table[0][2], table[1][0], table[0][0], table[1][2]

    key = 0
    eq = (part_1 * part_2) - (part_3 * part_4)
    if eq == 1:
        key = part_1
        if print_flag:
            print(f"d = {key} since ({part_1} * {part_2}) - ({part_3} * {part_4}) = 1")
    elif eq == -1:
        key = totient - part_1
        if print_flag:
            print(f"d = {totient} - {part_1} = {key} since ({part_1} * {part_2}) - ({part_3} * {part_4}) = -1")
    else:
        key = part_1
        if print_flag:
            print(f"Error. ({part_1} * {part_2}) - ({part_3} * {part_4}) = {eq}")
    return gcd_check, key

def sq_and_mul_steps(base, pwr, n, powers, steps, mod_results):
    if print_flag:
        print("\nPerforming Square and Multiply Algorithm:\n")
        print(f"{pwr} in binary is represented as {bin(pwr)[2:]}\n")
        for i in range(1, len(steps)):
            if steps[i] == "S":
                print(f"S => {base}^{powers[i]} = {mod_results[i - 1]}^2 mod {n} = {mod_results[i]}")
            else:
                print(f"M => {base}^{powers[i]} = ({mod_results[i - 1]} * {base}) mod {n} = {mod_results[i]}")

def sq_and_mul(base, pwr, n):
    # Need to calculate base^pwr mod n
    bit_count = floor(log2(pwr + 1))
    i = bit_count - 1
    steps = ["-"]

    powers = [1]
    mod_results = [base]
    while i != -1:
        if (pwr & (1 << i)) >> i == 1:
            powers.append(powers[-1] * 2)
            mod_results.append((mod_results[-1] ** 2) % n)
            steps.append("S")

            powers.append(powers[-1] + 1)
            mod_results.append((mod_results[-1] * base) % n)
            steps.append("M")
        else:
            powers.append(powers[-1] * 2)
            mod_results.append((mod_results[-1] ** 2) % n)
            steps.append("S")
        i -= 1

    sq_and_mul_steps(base, pwr, n, powers, steps, mod_results)
    return mod_results[-1]

def repeated_square_table_steps(pwr_mod_table, base, pwr, n, mod_calc, calc_steps):
    if print_flag:
        print("\nPerforming Repeated Squaring Algorithm (Fermat's Little Theorem):\n")
        print(f"({base}^{1}) mod {n} = {base}")
        for i in range(1, len(pwr_mod_table)):
            print(f"({base}^{pwr_mod_table[i][0]}) mod {n} = {pwr_mod_table[i][1]}")

        two_pwr_sum_str = ['(2^' + str((int)(log2(num))) + ')' for num in mod_calc[0]]
        sum_str = [str(num) for num in mod_calc[0]]
        print(f"\n{pwr} = {' + '.join(two_pwr_sum_str)} = {' + '.join(sum_str)}")
        print(f"The result of modular exponentiation is as follows:\n")

        pwr_mod_string = ''
        for i in range(0, len(calc_steps) - 1):
            pwr_mod_string = ('(' * (len(calc_steps[i]) - 1)) + str(calc_steps[i][0])
            for j in range(1, len(calc_steps[i])):
                pwr_mod_string += f" * {str(calc_steps[i][j])} mod {n})"
            if len(calc_steps[i]) > 2:
                pwr_mod_string += f" mod {n}"
            elif len(calc_steps[i]) == 2:
                pwr_mod_string += f" = {calc_steps[-1][0]}"
            print(pwr_mod_string)

def repeated_square(base, pwr, n):
    bit_count = floor(log2(pwr + 1))
    pwr_mod_table = [[1, base]]
    temp_pwr, temp_mod = 0, 0

    # Compute mod till base^bit_count
    for i in range(0, bit_count):
        temp_pwr = pwr_mod_table[-1][0] * 2
        temp_mod = (pwr_mod_table[-1][1] ** 2) % n
        pwr_mod_table.append([temp_pwr, temp_mod])

    mod_calc = [[],[]]
    i = 0
    while i != bit_count + 1:
        if (pwr & (1 << i)) >> i == 1:
            mod_calc[0].insert(0, 2 ** i)
            mod_calc[1].insert(0, pwr_mod_table[i][1])
        i += 1

    calc_steps = []
    calc_steps.append(mod_calc[1].copy())
    temp = []

    while len(temp) != 1:
        temp = calc_steps[-1].copy()
        temp[1] = (temp[0] * temp[1]) % n
        temp = temp[1:]
        calc_steps.append(temp)

    repeated_square_table_steps(pwr_mod_table, base, pwr, n, mod_calc, calc_steps)
    return calc_steps[-1][0]

def check_repeated_sq_implementation(base, pwr, n):
    sq_and_mul_ans = sq_and_mul(base, pwr, n)
    repeated_square_ans = repeated_square(base, pwr, n)

    if sq_and_mul_ans == repeated_square_ans:
        print("Answers from both methods match")
    else:
        print("Answers don't match. Check repeated sq implementation")

def get_partner_index(df_entries, student_name, curr_index):
    index = -1
    for i in range(curr_index + 1, len(df_entries)):
        if df_entries[i][COL_PARTNER] == student_name:
            index = i
            break
    if index == -1:
        raise Exception(f"Name not found: {student_name}")
    else:
        return index

def is_msg_found(df_entries, index):
    return df_entries[index][COL_D] != '?'

def check_calculations(file_path):
    df = read_csv(file_path, sep=',', header=0)
    df.columns = df.columns.str.strip()
    df.columns = df.columns.str.replace(" ", "")
    df.columns = df.columns.str.replace("\n", "")

    df_entries = df.values.tolist()
    checks_arr = [False] * len(df_entries)
    issue_count = 0

    for s_index in range(len(df_entries)):
        if not checks_arr[s_index]:
            p_index = get_partner_index(df_entries, df_entries[s_index][COL_NAME], s_index)

            # (s_e, s_n, p_msg) => (p_c); (s_d, s_n, p_c) => (p_msg)
            # (p_e, p_n, s_msg) => (s_c); (p_d, p_n, s_c) => (s_msg)
            s_e, p_e = int(df_entries[s_index][COL_E]), int(df_entries[p_index][COL_E])
            s_n, p_n = int(df_entries[s_index][COL_N]), int(df_entries[p_index][COL_N])
            s_c, p_c = df_entries[s_index][COL_C], df_entries[p_index][COL_C]
            s_name, p_name = df_entries[s_index][COL_NAME], df_entries[p_index][COL_NAME]
            s_msg, p_msg = df_entries[s_index][COL_PLAINTEXT], df_entries[p_index][COL_PLAINTEXT]

            if 'failed' not in s_msg and s_c != 'Absent':
                if int(s_c) != repeated_square(int(s_msg), p_e, p_n):
                    print(f"Error for row id {s_index} and {p_index}. {s_name}, {p_name}")
                    issue_count += 1
            checks_arr[s_index] = True

            if "failed" not in p_msg and p_c != 'Absent':
                if int(p_c) != repeated_square(int(p_msg), s_e, s_n):
                    print(f"Error for row id {p_index} and {s_index}. {s_name}, {p_name}")
                    issue_count += 1
            checks_arr[p_index] = True

    if issue_count == 0:
        print("No issues are detected.")
    else:
        print(f"{issue_count} issue(s) detected")

def brute_force(base, n):
    pwr_ans = []
    for i in range(1, n):
        if sq_and_mul(base, i, n) == 1499:
            pwr_ans.append(i)
    print("Ans: ", pwr_ans)

def main():
    if from_file:
        df = read_csv('cse548_rsa_partners_updated.csv', sep=',', header=0)

        df.columns = df.columns.str.strip()
        df.columns = df.columns.str.replace(" ", "")
        df.columns = df.columns.str.replace("\n", "")

        df_entries = df.values.tolist()

        print("row_number \t entry \t error")
        for s_index in range(len(df_entries)):
            if not is_msg_found(df_entries, s_index):
                p_index = get_partner_index(df_entries, df_entries[s_index][COL_NAME], s_index)

                # (s_e, s_n, p_msg) => (p_c); (s_d, s_n, p_c) => (p_msg)
                # (p_e, p_n, s_msg) => (s_c); (p_d, p_n, s_c) => (s_msg)
                s_e, p_e = int(df_entries[s_index][COL_E]), int(df_entries[p_index][COL_E])
                s_n, p_n = int(df_entries[s_index][COL_N]), int(df_entries[p_index][COL_N])
                s_c, p_c = df_entries[s_index][COL_C], df_entries[p_index][COL_C]
                s_name, p_name = df_entries[s_index][COL_NAME], df_entries[p_index][COL_NAME]
                s_msg, p_msg = '', ''

                # Calculate d for student
                s_p, s_q = factor_n_to_p_q(s_n)
                s_flag, s_d = tabular_extended_euclidian_algo(s_p, s_q, s_e)
                df_entries[s_index][COL_D] = str(s_d)
                if not s_flag:
                    print(s_index + 2, df_entries[s_index], "GCD check failed")

                # Calculate plaintext for partner
                if p_c == 'Absent':
                    print(p_index + 2, df_entries[p_index], "Invalid. Partner Absent")
                else:
                    if not use_repeated_sq:
                        s_msg = sq_and_mul(int(p_c), s_d, s_n)
                    else:
                        s_msg = repeated_square(int(p_c), s_d, s_n)
                    if int(p_c) > s_n:
                        print(p_index + 2, df_entries[p_index], "Invalid c > n")
                    else:
                        df_entries[p_index][COL_PLAINTEXT] = s_msg
                    if not s_flag:
                        df_entries[p_index][COL_PLAINTEXT] = s_msg
                        print(p_index + 2, df_entries[p_index], "Invalid partner d")

                # Calculate d for partner
                p_p, p_q = factor_n_to_p_q(p_n)
                p_flag, p_d = tabular_extended_euclidian_algo(p_p, p_q, p_e)
                df_entries[p_index][COL_D] = str(p_d)
                if not p_flag:
                    print(p_index + 2, df_entries[p_index], "GCD check failed")

                # Calculate plaintext for student
                if s_c == 'Absent':
                    print(s_index + 2, df_entries[s_index], "Invalid. Student Absent")
                else:
                    if not use_repeated_sq:
                        p_msg = sq_and_mul(int(s_c), p_d, p_n)
                    else:
                        p_msg = repeated_square(int(s_c), p_d, p_n)
                    if int(s_c) > p_n:
                        print(s_index + 2, df_entries[s_index], "Invalid c > n")
                    else:
                        df_entries[s_index][COL_PLAINTEXT] = p_msg
                    if not p_flag:
                        df_entries[s_index][COL_PLAINTEXT] = p_msg
                        print(s_index + 2, df_entries[s_index], "Invalid partner d")

        new_df = DataFrame(df_entries, columns=df.columns.values)
        file_name = "RSA_Results_" + ("carmichaels" if use_carmichaels_totient else "eulers") + ".csv"
        new_df.to_csv(file_name, index=False, header=True, columns=df.columns.tolist())
        print(f"Done. Results in {file_name}.")

    else:
        e, n, c = [], [], []
        print("================================")
        if not(len(e) == len(n) == len(c)):
            print("Error")
            exit()

        if len(e) == 0:
            e.append(int(input("Enter e: ")))
            n.append(int(input("Enter n: ")))
            c.append(int(input("Enter ciphertext: ")))

            p, q = factor_n_to_p_q(n[0])
            check_flag, d = tabular_extended_euclidian_algo(p, q, e[0])
            if not check_flag:
                print("Invalid inputs")
                exit()
            elif not use_repeated_sq:
                msg = sq_and_mul(c[0], d, n[0])
            else:
                msg = repeated_square(c[0], d, n[0])
            print(f"d: {d}, Message: {msg}")
            print("================================")
        else:
            for i in range(0, len(e)):
                p, q = factor_n_to_p_q(n[i])
                check_flag, d = tabular_extended_euclidian_algo(p, q, e[i])
                if not check_flag:
                    print("Invalid inputs")
                    continue
                elif not use_repeated_sq:
                    msg = sq_and_mul(c[i], d, n[i])
                else:
                    msg = repeated_square(c[i], d, n[i])
                print(f"e{i}: {e[i]}, n{i}: {n[i]}, c{i}: {c[i]}")
                print(f"d{i}: {d}, Message_{i}: {msg}")
                print("================================")

if __name__ == "__main__":
    main()
