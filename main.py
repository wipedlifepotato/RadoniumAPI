#!/bin/env python3 
import os
import sys
import getopt
import configparser
import logging
import uvicorn

from database import init_db
from app import set_proxy
from rdkit_router import set_proxy as set_rdkit_proxy


def parse_config():
    host = "127.0.0.1"
    port = 1235
    proxy_address = "127.0.0.1:9050"
    database_url = "sqlite:///cache.db"

    # Track which args were explicitly set via CLI
    cli_set = set()

    def usage():
        print("""
Usage:
  -h, --host=<host>        Bind host (default: 127.0.0.1)
  -p, --port=<port>        Bind port (default: 1235)
  -s, --socks=<proxy>      SOCKS proxy address (default: 127.0.0.1:9050)
  -d, --db=<url>           Database connection URL (default: sqlite:///cache.db)
  -u, --usage              Show this help message
        """)

    try:
        opts, args = getopt.getopt(
            sys.argv[1:], "uh:p:s:d:", ["usage", "host=", "port=", "socks=", "db="]
        )
    except getopt.GetoptError as err:
        print(err)
        usage()
        sys.exit(2)

    for o, a in opts:
        if o in ("-h", "--host"):
            host = str(a)
            cli_set.add("host")
        elif o in ("-p", "--port"):
            port = int(a)
            cli_set.add("port")
        elif o in ("-s", "--socks"):
            proxy_address = str(a)
            cli_set.add("proxy")
        elif o in ("-d", "--db"):
            database_url = str(a)
            cli_set.add("db")
        elif o in ("-u", "--usage"):
            usage()
            sys.exit(0)

    # config.ini only fills values NOT set via CLI
    config_file = "config.ini"
    if os.path.exists(config_file):
        config = configparser.ConfigParser()
        config.read(config_file)

        if "server" in config:
            if "host" not in cli_set:
                host = config["server"].get("host", host)
            if "port" not in cli_set:
                port = config["server"].getint("port", port)
            if "proxy" not in cli_set:
                proxy_address = config["server"].get("proxy", proxy_address)

        if "database" in config:
            if "db" not in cli_set:
                database_url = config["database"].get("url", database_url)

    return host, port, proxy_address, database_url


def main():
    host, port, proxy_address, database_url = parse_config()

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )

    init_db(database_url)
    set_proxy(proxy_address)
    set_rdkit_proxy(proxy_address)

    print(f"""
{'='*60}
  SMILES API Rdkit v2.0.0
{'='*60}
  Сервер:       http://{host}:{port}
  Основной клиент (JSME): http://{host}:{port}/
  Swagger UI:    http://{host}:{port}/docs
  ReDoc:         http://{host}:{port}/redoc
  RDKit API:     http://{host}:{port}/rdkit/api/
{'='*60}
""")

    uvicorn.run("app:app", host=host, port=port, reload=False)


if __name__ == "__main__":
    main()
