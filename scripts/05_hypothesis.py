from hypothesis import build_h1

if __name__ == "__main__":
    status = build_h1()["status"]
    print("Preregistered H1:", "on hold" if status == "hold" else status.replace("_", " "))
