"""Le o .cnd do problem type e imprime, para uma condicao, os campos (QUESTION) e os valores padrao (VALUE) em ordem."""
import re, sys
def campos(cnd, nome):
    txt = open(cnd, encoding="latin-1").read()
    blocos = re.split(r"\nNUMBER:\s*\d+\s+CONDITION:\s*", "\n" + txt)
    for b in blocos[1:]:
        cab = b.split("\n", 1)[0].strip()
        if cab != nome:
            continue
        qs, vs = [], []
        for linha in b.split("\n"):
            if linha.startswith("QUESTION:"):
                qs.append(linha[len("QUESTION:"):].strip())
            elif linha.startswith("VALUE:"):
                vs.append(linha[len("VALUE:"):].strip())
            elif linha.startswith("END CONDITION"):
                break
        return list(zip(qs, vs))
    raise KeyError(nome)
if __name__ == "__main__":
    for q, v in campos(sys.argv[1], sys.argv[2]):
        print(f"{q[:90]:90s} = {v}")
