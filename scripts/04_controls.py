from controls import build_controls

if __name__ == "__main__":
    status = build_controls()["status"]
    print("Preregistered positive control:", status.replace("_", " "))
