# Brainstorm (30 novembre – 4 décembre 2026)

* [`brainstorm.md`](brainstorm.md) : le brainstorm lui-même, entre Matthieu et
  plusieurs LLM (Claude, Codex, Gemini, synthèses de Qwen). Le protocole figure
  dans son premier paragraphe.
* [`plan_action.md`](plan_action.md) : le plan d'action qui en est issu
  (papier III, préparation du papier IV, règles du projet).

Le Papier IV a quitté ce dépôt le 11 décembre 2026 pour le dépôt frère [CG_4](https://github.com/MatthieuTricottet/CG_4)
(pré-enregistrement, idées, registre et scripts de conception, dont
`tour4_preenregistrement_plan.py`). Le brainstorm et le plan restent ici comme
archive commune ; CG_4 en garde une copie figée.
* `claude_tests/`, `codex_tests/`, `gemini_tests/` : les scripts pilotes de
  chaque LLM. Chaque `script.py` imprime un rapport, archivé dans `script.txt`.

## Relancer les scripts

Depuis la mise en place du projet (4 décembre 2026), les scripts lisent leurs
chemins dans `cg3.paths` et écrivent leurs chiffres principaux dans
`paper/values/`. On les lance depuis la racine du projet avec le pipeline :

```bash
.venv/bin/python -m cg3 --author claude          # les scripts rapides de Claude
.venv/bin/python -m cg3 --only codex_audit_plan  # un seul script
.venv/bin/python -m cg3 --all                    # tous, modèles jouets compris
```

Les commandes données dans les README de chaque dossier (`/usr/bin/python3`,
`../CG_Gals/.venv_clean/bin/python`, chemins `../CG_Gals/data` ou
`paper 2 data/`) décrivent l'exécution d'origine et ne sont plus valables.

Tous ces résultats sont exploratoires : ils ont été obtenus avant l'ouverture
du registre des analyses ([`../docs/registre_analyses.md`](../docs/registre_analyses.md)).
