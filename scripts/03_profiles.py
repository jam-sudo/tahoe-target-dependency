from profiles import build_profiles

if __name__ == "__main__":
    status = build_profiles()
    print("Preregistered profiles:", status.replace("_", " "))
