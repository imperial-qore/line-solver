clear P T E A AvgTable

fprintf(1,'This example illustrates the Sock Shop LQN of the ATOM autoscaler\n')
fprintf(1,'(Gias, Casale, Woodside, ICDCS 2019), refined against the source of the\n')
fprintf(1,'Sock Shop services, with task and processor replication, fan-in/fan-out\n')
fprintf(1,'and an OR-fork choosing one request type per client cycle.\n')

% Demands, replication and the request mix are those of Fig. 3 of the paper.
% The structure follows the application rather than the figure:
% - Each user cycle issues exactly ONE HTTP request (an OR-fork at the
%   client), and every request type has its own entry at the router and the
%   front-end: Home, CatalogList, CatalogItem, CartGet, CartAdd, CartDelete.
%   The figure folded List/Item into one Catalog entry and Get/Add/Delete
%   into one Carts entry. The mix is the figure's: Home 0.34, Catalog 0.34
%   split evenly over List and Item, Carts 0.32 split evenly over Get, Add
%   and Delete.
% - CartAdd calls CatalogSvc.Item before CartsSvc.Add: the front-end looks
%   the price up in the catalogue (POST /cart in front-end/api/cart/index.js).
% - Router (Traefik, Go), FrontEnd (Node.js event loop, non-blocking I/O)
%   and CatalogSvc (Go, no sql.DB connection cap) hold no thread while
%   waiting for a reply, so they are infinite-thread tasks. The FrontEnd
%   processor is FCFS, since the single event loop runs each callback to
%   completion. CartsSvc is Spring Boot on Tomcat, 200 worker threads by
%   default. CatalogDb {151} and CartsDb {100} are the MySQL max_connections
%   and MongoDB Java driver pool defaults, as in the figure.
% - CartsDb operations per carts request, counted in the carts service with
%   an item in the cart (one cart load is 2 queries, the cart plus a bulk
%   fetch of its @DBRef items): Get 2, Add 8, Delete 8. The per-operation
%   demand is the figure's 2.2 ms divided by the mean of 6 operations per
%   carts request, so a carts request still costs CartsDb 2.2 ms on average.
% Call means: LINE reads a call mean under fan-out as the TOTAL over the
% callee replicas (LQNS reads it per replica), so a call mean of 1 here is
% one call.

model = LayeredNetwork('atom_icdcs19');

%% Processors, one CPU per container replica
P{1} = Processor(model, 'ClientProc', Inf, SchedStrategy.INF);
P{2} = Processor(model, 'Proc1', 1, SchedStrategy.PS);    % edge router
P{3} = Processor(model, 'Proc2', 1, SchedStrategy.FCFS);  % front-end event loop
P{3}.setReplication(2);
P{4} = Processor(model, 'Proc3', 1, SchedStrategy.PS);    % catalogue
P{4}.setReplication(3);
P{5} = Processor(model, 'Proc4', 1, SchedStrategy.PS);    % carts
P{6} = Processor(model, 'Proc5', 1, SchedStrategy.PS);    % catalogue-db
P{7} = Processor(model, 'Proc6', 1, SchedStrategy.PS);    % carts-db

%% Tasks
T{1} = Task(model, 'Client', 3000, SchedStrategy.REF).on(P{1}).setThinkTime(Exp.fitMean(7.0));
T{2} = Task(model, 'Router', Inf, SchedStrategy.INF).on(P{2});
T{3} = Task(model, 'FrontEnd', Inf, SchedStrategy.INF).on(P{3});
T{3}.setReplication(2);
T{4} = Task(model, 'CatalogSvc', Inf, SchedStrategy.INF).on(P{4});
T{4}.setReplication(3);
T{5} = Task(model, 'CartsSvc', 200, SchedStrategy.FCFS).on(P{5});
T{6} = Task(model, 'CatalogDb', 151, SchedStrategy.FCFS).on(P{6});
T{7} = Task(model, 'CartsDb', 100, SchedStrategy.FCFS).on(P{7});

%% Fan-out (caller side) and fan-in (callee side), repl(a)*O = repl(b)*I
T{2}.setFanOut('FrontEnd', 2);
T{3}.setFanIn('Router', 1);
T{3}.setFanOut('CatalogSvc', 3);
T{4}.setFanIn('FrontEnd', 2);
T{3}.setFanOut('CartsSvc', 1);
T{5}.setFanIn('FrontEnd', 2);
T{4}.setFanOut('CatalogDb', 1);
T{6}.setFanIn('CatalogSvc', 3);

%% Entries: one per request type at the router and at the front-end
reqs = {'Home', 'CatalogList', 'CatalogItem', 'CartGet', 'CartAdd', 'CartDelete'};
routeNames = {'RouteHome', 'RouteList', 'RouteItem', 'RouteCartGet', 'RouteCartAdd', 'RouteCartDelete'};
Browse = Entry(model, 'Browse').on(T{1});
for k = 1:6
    Route{k} = Entry(model, routeNames{k}).on(T{2});
end
for k = 1:6
    FE{k} = Entry(model, reqs{k}).on(T{3});
end
List = Entry(model, 'List').on(T{4});
Item = Entry(model, 'Item').on(T{4});
Get = Entry(model, 'Get').on(T{5});
Add = Entry(model, 'Add').on(T{5});
Delete = Entry(model, 'Delete').on(T{5});
CatalogQuery = Entry(model, 'CatalogQuery').on(T{6});
CartsQuery = Entry(model, 'CartsQuery').on(T{7});

%% Client: each cycle issues exactly one request, chosen by the mix
reqActs = {'RHome', 'RList', 'RItem', 'RCartGet', 'RCartAdd', 'RCartDelete'};
ABrowse = Activity(model, 'ABrowse', Immediate()).on(T{1}).boundTo(Browse);
for k = 1:6
    R{k} = Activity(model, reqActs{k}, Immediate()).on(T{1}).synchCall(Route{k}, 1.0);
end
ADone = Activity(model, 'ADone', Immediate()).on(T{1});
T{1}.addPrecedence(ActivityPrecedence.OrFork(ABrowse, R, [0.34, 0.17, 0.17, 0.32/3, 0.32/3, 0.32/3]));
T{1}.addPrecedence(ActivityPrecedence.OrJoin(R, ADone));

%% Router: forwards each route to its front-end handler
for k = 1:6
    Activity(model, ['A', routeNames{k}], Exp.fitMean(0.0012)).on(T{2}).boundTo(Route{k}).synchCall(FE{k}, 1.0).repliesTo(Route{k});
end

%% Front-end handlers
Activity(model, 'AHome', Exp.fitMean(0.0021)).on(T{3}).boundTo(FE{1}).repliesTo(FE{1});
Activity(model, 'ACatalogList', Exp.fitMean(0.0037)).on(T{3}).boundTo(FE{2}).synchCall(List, 1.0).repliesTo(FE{2});
Activity(model, 'ACatalogItem', Exp.fitMean(0.0037)).on(T{3}).boundTo(FE{3}).synchCall(Item, 1.0).repliesTo(FE{3});
Activity(model, 'ACartGet', Exp.fitMean(0.0051)).on(T{3}).boundTo(FE{4}).synchCall(Get, 1.0).repliesTo(FE{4});
Activity(model, 'ACartAdd', Exp.fitMean(0.0051)).on(T{3}).boundTo(FE{5}).synchCall(Item, 1.0).synchCall(Add, 1.0).repliesTo(FE{5});
Activity(model, 'ACartDelete', Exp.fitMean(0.0051)).on(T{3}).boundTo(FE{6}).synchCall(Delete, 1.0).repliesTo(FE{6});

%% Catalogue service: one MySQL query per request
Activity(model, 'AList', Exp.fitMean(0.0022)).on(T{4}).boundTo(List).synchCall(CatalogQuery, 1.0).repliesTo(List);
Activity(model, 'AItem', Exp.fitMean(0.0019)).on(T{4}).boundTo(Item).synchCall(CatalogQuery, 1.0).repliesTo(Item);

%% Carts service: MongoDB operations per request (see the header)
Activity(model, 'AGet', Exp.fitMean(0.0048)).on(T{5}).boundTo(Get).synchCall(CartsQuery, 2.0).repliesTo(Get);
Activity(model, 'AAdd', Exp.fitMean(0.0174)).on(T{5}).boundTo(Add).synchCall(CartsQuery, 8.0).repliesTo(Add);
Activity(model, 'ADelete', Exp.fitMean(0.0056)).on(T{5}).boundTo(Delete).synchCall(CartsQuery, 8.0).repliesTo(Delete);

%% Databases
Activity(model, 'ACatalogQuery', Exp.fitMean(0.0013)).on(T{6}).boundTo(CatalogQuery).repliesTo(CatalogQuery);
Activity(model, 'ACartsQuery', Exp.fitMean(0.0022/6)).on(T{7}).boundTo(CartsQuery).repliesTo(CartsQuery);

%% Solve using LN with MVA
AvgTable{1} = LN(model,'verbose',false).getAvgTable;
fprintf(1, '\nLN(MVA) Results:\n');
disp(AvgTable{1});
