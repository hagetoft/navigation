# avanza-mcp-remote

Kör [`avanza-mcp`](https://pypi.org/project/avanza-mcp/) som fjärrserver, så att Claude kan hämta marknadsdata från Avanza i webben, datorn och mobilen.

Servern ger öppen marknadsdata om aktier, fonder, ETF:er, certifikat, warranter och terminer. Den har ingen koppling till något Avanza-konto och kan inte lägga ordrar. Kurserna är inte garanterat i realtid.

> `avanza-mcp` är ett inofficiellt tredjepartspaket utan koppling till Avanza Bank AB. Det kan sluta fungera om Avanza ändrar sina tjänster.

## Innehåll

| Fil | Syfte |
|---|---|
| `avanza_remote/server.py` | Startpunkt för fjärrservern |
| `avanza_remote/requirements.txt` | Låser versionen av `avanza-mcp` |
| `avanza_remote/test_server.py` | Kontrollerar att servern laddar och bara har publika verktyg |
| `.mcp.json` | Ger Claude Code tillgång till Avanza i det här repot |

## Publicera på FastMCP Gateway

Skapa en server på [horizon.prefect.io](https://horizon.prefect.io) från det här repot:

- **Entrypoint:** `avanza_remote/server.py:mcp`
- **Requirements:** `avanza_remote/requirements.txt`
- **Autentisering:** låt den vara på

Lägg sedan till serverns adress, `https://<namn>.fastmcp.app/mcp`, i Claude under **Customize → Connectors → Add custom connector**.

## Köra lokalt

Kräver [uv](https://docs.astral.sh/uv/).

```bash
uv run --no-project --python 3.12 --with-requirements avanza_remote/requirements.txt \
  fastmcp run avanza_remote/server.py:mcp --transport http
```

Servern finns då på `http://localhost:8000/mcp`.

## Testa

```bash
uv run --no-project --python 3.12 --with pytest --with-requirements avanza_remote/requirements.txt pytest
```

## Uppdatera avanza-mcp

Ändra versionen i både `avanza_remote/requirements.txt` och `.mcp.json`, kör testet och publicera om servern.
