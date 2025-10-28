def f_liniowa(w, x0, x1):
    # y punktu o x = w leżącego na prostej przechodzącej przez (x0, 0) i (x1, 1)
    a = 1 / (x1 - x0)
    b = -x0 * a
    # y = ax + b
    wartosc = (w - x0) / (x1 - x0)
    wart = a * w + b
    if wartosc > 1:
        return 1
    elif wartosc < 0:
        return 0

    return wartosc


def rozmycie_wyjscia(do0, od0, do1, od1, poczatek, koniec, krok):
    wyjscie = list()
    for i in range(poczatek, do1, krok):
        wyjscie.append([i, f_liniowa(i, do0, od1)])
    for i in range(do1, koniec, krok):
        wyjscie.append([i, f_liniowa(i, do1, od0)])
    return wyjscie


def output_fuzzification(self):
    # lista takich list: [wartość F, waga]
    o_flduza = list()
    o_flmala = list()
    o_fpmala = list()
    o_fpduza = list()
    o_f0 = list()
    for i in range(-170, -70, 10):
        o_flduza.append([i, 1])
        o_flmala.append([i, 0])
        o_fpmala.append([i, 0])
        o_fpduza.append([i, 0])
        o_fpduza.append([i, 0])
        o_f0.append([i, 0])
    for i in range(-70, -30, 10):
        o_fpmala.append([i, 0])
        o_fpduza.append([i, 0])
        o_flduza.append([i, -0.025 * i - 0.75])
        o_flmala.append([i, 0.025 * i + 1.75])
        o_f0.append([i, 0])
    for i in range(-30, -20, 10):
        o_fpmala.append([i, 0])
        o_fpduza.append([i, 0])
        o_flmala.append([i, 1])
        o_flduza.append([i, 0])
        o_f0.append([i, 0])
    for i in range(-20, 0, 10):
        o_fpmala.append([i, 0])
        o_fpduza.append([i, 0])
        o_flmala.append([i, -0.05 * i])
        o_flduza.append([i, 0])
        o_f0.append([i, 0.05 * i + 1])
    for i in range(0, 20, 10):
        o_fpmala.append([i, 0.05 * i])
        o_fpduza.append([i, 0])
        o_flmala.append([i, 0])
        o_flduza.append([i, 0])
        o_f0.append([i, -0.05 * i + 1])
    for i in range(20, 30, 10):
        o_fpmala.append([i, 1])
        o_fpduza.append([i, 0])
        o_flmala.append([i, 0])
        o_flduza.append([i, 0])
        o_f0.append([i, 0])
    for i in range(30, 70, 10):
        o_fpmala.append([i, -0.025 * i + 1.75])
        o_fpduza.append([i, 0.025 * i - 0.75])
        o_flmala.append([i, 0])
        o_flduza.append([i, 0])
        o_f0.append([i, 0])
    for i in range(70, 171, 10):
        o_fpmala.append([i, 0])
        o_fpduza.append([i, 1])
        o_flmala.append([i, 0])
        o_flduza.append([i, 0])
        o_f0.append([i, 0])

    output = {'mocno_w_lewo': o_flduza, 'lekko_w_lewo:': o_flmala, 'lekko_w_prawo': o_fpmala,
              'mocno_w_prawo': o_fpduza, 'nie_ruszaj': o_f0}
    # print(f'output: {output}')
    return output