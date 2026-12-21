from concurrent.futures import ThreadPoolExecutor

from sweep import case, fresh


def repeat(um):
    name = f"m{um}_1.0_low_repeat"
    if not fresh(name):
        case(name, 1.0, um, "low", 0.002, 3.0, seed=7812)


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(repeat, [50, 200]))
