"""
Layered Queueing Network - Sock Shop model of the ATOM autoscaler (ICDCS 2019)

This example demonstrates:
- The Sock Shop LQN of A. U. Gias, G. Casale, M. Woodside, "ATOM: Model-Driven
  Autoscaling for Microservices", ICDCS 2019, refined against the source of
  the Sock Shop services (microservices-demo: edge-router, front-end,
  catalogue, carts)
- Task and processor replication (FrontEnd <2>, CatalogSvc <3>) with
  fan-in/fan-out between the replicated tasks
- A probabilistic OR-fork choosing one request type per client cycle
- Infinite-thread tasks for non-blocking servers next to finite thread pools

Demands, replication and the request mix are those of Fig. 3 of the paper.
The structure follows the application rather than the figure:
- Each user cycle issues exactly ONE HTTP request (an OR-fork at the client),
  and every request type has its own entry at the router and the front-end:
  Home, CatalogList, CatalogItem, CartGet, CartAdd, CartDelete. The figure
  folded List/Item into one Catalog entry and Get/Add/Delete into one Carts
  entry. The mix is the figure's: Home 0.34, Catalog 0.34 split evenly over
  List and Item, Carts 0.32 split evenly over Get, Add and Delete.
- CartAdd calls CatalogSvc.Item before CartsSvc.Add: the front-end looks the
  price up in the catalogue (POST /cart in front-end/api/cart/index.js).
- Router (Traefik, Go), FrontEnd (Node.js event loop, non-blocking I/O) and
  CatalogSvc (Go, no sql.DB connection cap) hold no thread while waiting for a
  reply, so they are infinite-thread tasks. The FrontEnd processor is FCFS,
  since the single event loop runs each callback to completion. CartsSvc is
  Spring Boot on Tomcat, 200 worker threads by default. CatalogDb {151} and
  CartsDb {100} are the MySQL max_connections and MongoDB Java driver pool
  defaults, as in the figure.
- CartsDb operations per carts request, counted in the carts service with an
  item in the cart (one cart load is 2 queries, the cart plus a bulk fetch of
  its @DBRef items): Get 2, Add 8, Delete 8. The per-operation demand is the
  figure's 2.2 ms divided by the mean of 6 operations per carts request, so a
  carts request still costs CartsDb 2.2 ms on average.

Call means: LINE reads a call mean under fan-out as the TOTAL over the callee
replicas (LQNS reads it per replica), so a call mean of 1 here is one call.
"""

from line_solver import *


def lqn_atom_icdcs19():
    model = LayeredNetwork('atom_icdcs19')

    # Processors, one CPU per container replica
    P0 = Processor(model, 'ClientProc', float('inf'), SchedStrategy.INF)
    P1 = Processor(model, 'Proc1', 1, SchedStrategy.PS)     # edge router
    P2 = Processor(model, 'Proc2', 1, SchedStrategy.FCFS)   # front-end event loop
    P2.setReplication(2)
    P3 = Processor(model, 'Proc3', 1, SchedStrategy.PS)     # catalogue
    P3.setReplication(3)
    P4 = Processor(model, 'Proc4', 1, SchedStrategy.PS)     # carts
    P5 = Processor(model, 'Proc5', 1, SchedStrategy.PS)     # catalogue-db
    P6 = Processor(model, 'Proc6', 1, SchedStrategy.PS)     # carts-db

    # Tasks
    T0 = Task(model, 'Client', 3000, SchedStrategy.REF).on(P0).setThinkTime(Exp.fitMean(7.0))
    T1 = Task(model, 'Router', float('inf'), SchedStrategy.INF).on(P1)
    T2 = Task(model, 'FrontEnd', float('inf'), SchedStrategy.INF).on(P2)
    T2.setReplication(2)
    T3 = Task(model, 'CatalogSvc', float('inf'), SchedStrategy.INF).on(P3)
    T3.setReplication(3)
    T4 = Task(model, 'CartsSvc', 200, SchedStrategy.FCFS).on(P4)
    T5 = Task(model, 'CatalogDb', 151, SchedStrategy.FCFS).on(P5)
    T6 = Task(model, 'CartsDb', 100, SchedStrategy.FCFS).on(P6)

    # Fan-out (caller side) and fan-in (callee side), repl(a)*O = repl(b)*I
    T1.setFanOut('FrontEnd', 2)
    T2.setFanIn('Router', 1)
    T2.setFanOut('CatalogSvc', 3)
    T3.setFanIn('FrontEnd', 2)
    T2.setFanOut('CartsSvc', 1)
    T4.setFanIn('FrontEnd', 2)
    T3.setFanOut('CatalogDb', 1)
    T5.setFanIn('CatalogSvc', 3)

    # Entries: one per request type at the router and at the front-end
    Browse = Entry(model, 'Browse').on(T0)
    RouteHome = Entry(model, 'RouteHome').on(T1)
    RouteList = Entry(model, 'RouteList').on(T1)
    RouteItem = Entry(model, 'RouteItem').on(T1)
    RouteCartGet = Entry(model, 'RouteCartGet').on(T1)
    RouteCartAdd = Entry(model, 'RouteCartAdd').on(T1)
    RouteCartDelete = Entry(model, 'RouteCartDelete').on(T1)
    Home = Entry(model, 'Home').on(T2)
    CatalogList = Entry(model, 'CatalogList').on(T2)
    CatalogItem = Entry(model, 'CatalogItem').on(T2)
    CartGet = Entry(model, 'CartGet').on(T2)
    CartAdd = Entry(model, 'CartAdd').on(T2)
    CartDelete = Entry(model, 'CartDelete').on(T2)
    List = Entry(model, 'List').on(T3)
    Item = Entry(model, 'Item').on(T3)
    Get = Entry(model, 'Get').on(T4)
    Add = Entry(model, 'Add').on(T4)
    Delete = Entry(model, 'Delete').on(T4)
    CatalogQuery = Entry(model, 'CatalogQuery').on(T5)
    CartsQuery = Entry(model, 'CartsQuery').on(T6)

    # Client: each cycle issues exactly one request, chosen by the mix
    ABrowse = Activity(model, 'ABrowse', Immediate()).on(T0).boundTo(Browse)
    RHome = Activity(model, 'RHome', Immediate()).on(T0).synchCall(RouteHome, 1.0)
    RList = Activity(model, 'RList', Immediate()).on(T0).synchCall(RouteList, 1.0)
    RItem = Activity(model, 'RItem', Immediate()).on(T0).synchCall(RouteItem, 1.0)
    RCartGet = Activity(model, 'RCartGet', Immediate()).on(T0).synchCall(RouteCartGet, 1.0)
    RCartAdd = Activity(model, 'RCartAdd', Immediate()).on(T0).synchCall(RouteCartAdd, 1.0)
    RCartDelete = Activity(model, 'RCartDelete', Immediate()).on(T0).synchCall(RouteCartDelete, 1.0)
    ADone = Activity(model, 'ADone', Immediate()).on(T0)
    requests = [RHome, RList, RItem, RCartGet, RCartAdd, RCartDelete]
    T0.addPrecedence(ActivityPrecedence.OrFork(
        ABrowse, requests, [0.34, 0.17, 0.17, 0.32 / 3, 0.32 / 3, 0.32 / 3]))
    T0.addPrecedence(ActivityPrecedence.OrJoin(requests, ADone))

    # Router: forwards each route to its front-end handler
    routes = [(RouteHome, Home), (RouteList, CatalogList), (RouteItem, CatalogItem),
              (RouteCartGet, CartGet), (RouteCartAdd, CartAdd), (RouteCartDelete, CartDelete)]
    for route, handler in routes:
        Activity(model, 'A' + route.name, Exp.fitMean(0.0012)).on(T1).boundTo(route) \
            .synchCall(handler, 1.0).repliesTo(route)

    # Front-end handlers
    Activity(model, 'AHome', Exp.fitMean(0.0021)).on(T2).boundTo(Home).repliesTo(Home)
    Activity(model, 'ACatalogList', Exp.fitMean(0.0037)).on(T2).boundTo(CatalogList) \
        .synchCall(List, 1.0).repliesTo(CatalogList)
    Activity(model, 'ACatalogItem', Exp.fitMean(0.0037)).on(T2).boundTo(CatalogItem) \
        .synchCall(Item, 1.0).repliesTo(CatalogItem)
    Activity(model, 'ACartGet', Exp.fitMean(0.0051)).on(T2).boundTo(CartGet) \
        .synchCall(Get, 1.0).repliesTo(CartGet)
    Activity(model, 'ACartAdd', Exp.fitMean(0.0051)).on(T2).boundTo(CartAdd) \
        .synchCall(Item, 1.0).synchCall(Add, 1.0).repliesTo(CartAdd)
    Activity(model, 'ACartDelete', Exp.fitMean(0.0051)).on(T2).boundTo(CartDelete) \
        .synchCall(Delete, 1.0).repliesTo(CartDelete)

    # Catalogue service: one MySQL query per request
    Activity(model, 'AList', Exp.fitMean(0.0022)).on(T3).boundTo(List) \
        .synchCall(CatalogQuery, 1.0).repliesTo(List)
    Activity(model, 'AItem', Exp.fitMean(0.0019)).on(T3).boundTo(Item) \
        .synchCall(CatalogQuery, 1.0).repliesTo(Item)

    # Carts service: MongoDB operations per request (see the module docstring)
    Activity(model, 'AGet', Exp.fitMean(0.0048)).on(T4).boundTo(Get) \
        .synchCall(CartsQuery, 2.0).repliesTo(Get)
    Activity(model, 'AAdd', Exp.fitMean(0.0174)).on(T4).boundTo(Add) \
        .synchCall(CartsQuery, 8.0).repliesTo(Add)
    Activity(model, 'ADelete', Exp.fitMean(0.0056)).on(T4).boundTo(Delete) \
        .synchCall(CartsQuery, 8.0).repliesTo(Delete)

    # Databases
    Activity(model, 'ACatalogQuery', Exp.fitMean(0.0013)).on(T5).boundTo(CatalogQuery) \
        .repliesTo(CatalogQuery)
    Activity(model, 'ACartsQuery', Exp.fitMean(0.0022 / 6)).on(T6).boundTo(CartsQuery) \
        .repliesTo(CartsQuery)

    return model


if __name__ == '__main__':
    model = lqn_atom_icdcs19()

    # Solve using LN with MVA
    avg_table_ln = LN(model).get_avg_table()
    print('\nLN(MVA) Results:')
    print(avg_table_ln)
