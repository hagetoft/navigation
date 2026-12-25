import asyncio

from fastmcp import Client

from server import mcp

ACCOUNT_TOOLS = {"connect_avanza", "get_accounts", "get_holdings", "get_transactions"}


def test_server_exposes_only_public_market_data():
    async def tool_names():
        async with Client(mcp) as client:
            return {tool.name for tool in await client.list_tools()}

    names = asyncio.run(tool_names())
    assert {"search_instruments", "get_stock_quote", "get_fund_info"} <= names
    assert not names & ACCOUNT_TOOLS
